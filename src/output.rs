//! Path checks and owned temporary output. Only completed runs replace files.

use crate::{DnoiseError, Result};
use std::fs::{self, File, OpenOptions, TryLockError};
use std::path::{Component, Path, PathBuf};
use tempfile::{Builder, TempDir};

/// Resolve existing ancestors (including symlinks) and normalize missing suffixes.
pub fn resolved_path(path: &Path) -> Result<PathBuf> {
    let absolute = if path.is_absolute() {
        path.to_owned()
    } else {
        std::env::current_dir()?.join(path)
    };
    let mut result = PathBuf::new();
    for part in absolute.components() {
        match part {
            // A Windows drive/UNC prefix is not a filesystem path on its own,
            // especially the verbatim prefix returned by canonicalize(). Wait
            // for RootDir before querying it.
            Component::Prefix(prefix) => result.push(prefix.as_os_str()),
            Component::ParentDir => {
                result.pop();
            }
            Component::CurDir => {}
            component => {
                result.push(component.as_os_str());
                match fs::symlink_metadata(&result) {
                    Ok(_) => result = result.canonicalize()?,
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                    Err(e) => return Err(e.into()),
                }
            }
        }
    }
    Ok(result)
}

/// Reject equal paths and either directory containing the other, including the
/// case where the two paths reach one directory by different routes.
///
/// Comparing paths is not enough on its own. `canonicalize` resolves symlinks
/// but not bind mounts, hard links or drive substitutions, so two paths can
/// normalize to different strings and still name the same directory. Replacing
/// such an output deletes the input, so the identity of the files themselves is
/// compared as well.
pub fn check_disjoint(input: &Path, output: &Path) -> Result<()> {
    let a = resolved_path(input)?;
    let b = resolved_path(output)?;
    if a.starts_with(&b) || b.starts_with(&a) {
        return Err(DnoiseError::InvalidInput(format!(
            "input and output paths overlap: {} and {}",
            input.display(),
            output.display()
        )));
    }
    check_not_aliased(&a, &b)
}

/// What [`identity`] compares.
#[cfg(unix)]
type Identity = (u64, u64);
/// What [`identity`] compares.
#[cfg(not(unix))]
type Identity = same_file::Handle;

/// Identity of an existing file or directory, independent of the path used to
/// reach it. `None` when the path does not exist.
///
/// On Unix this is the device and inode from `stat`, which neither opens the
/// path nor needs read permission on it: opening blocks forever on a FIFO, and
/// fails on a directory that grants search but not read, which would let such
/// a directory skip the check. Elsewhere it is the open handle's volume serial
/// number and file index.
#[cfg(unix)]
fn identity(path: &Path) -> Result<Option<Identity>> {
    use std::os::unix::fs::MetadataExt;
    match fs::metadata(path) {
        Ok(meta) => Ok(Some((meta.dev(), meta.ino()))),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        // `stat` is refused only when an ancestor denies search, and then no
        // run can read or write the path either: that open reports the error.
        Err(e) if e.kind() == std::io::ErrorKind::PermissionDenied => Ok(None),
        Err(e) => Err(e.into()),
    }
}

#[cfg(not(unix))]
fn identity(path: &Path) -> Result<Option<Identity>> {
    match same_file::Handle::from_path(path) {
        Ok(handle) => Ok(Some(handle)),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        // A path we may not open cannot be compared. Treat it as unknown rather
        // than failing a run that never touches it; the open of the real input
        // or output reports the permission error with its own path.
        Err(e) if e.kind() == std::io::ErrorKind::PermissionDenied => Ok(None),
        Err(e) => Err(e.into()),
    }
}

/// Reject any pair where one path and the other, or one of the other's existing
/// ancestors, are the same file on disk. Both directions are checked: the
/// output can be the input reached another way, and it can also sit inside it.
fn check_not_aliased(input: &Path, output: &Path) -> Result<()> {
    for (one, two) in [(input, output), (output, input)] {
        let Some(id) = identity(one)? else { continue };
        for ancestor in two.ancestors() {
            if let Some(other) = identity(ancestor)?
                && other == id
            {
                return Err(DnoiseError::InvalidInput(format!(
                    "input and output reach the same file on disk by two different \
                     paths, so writing the output would destroy the input: {} and {} \
                     (a bind mount, a hard link or a substituted drive)",
                    one.display(),
                    ancestor.display()
                )));
            }
        }
    }
    Ok(())
}

/// A destination may only be replaced when it is empty or is itself a `.d`
/// folder. `--force` used to move any existing directory aside and then delete
/// it, so an output path that pointed at an ordinary folder destroyed it.
///
/// A folder holding only the metadata files a desktop shell drops into any
/// folder it shows (`.DS_Store`, `desktop.ini`, `Thumbs.db`) counts as empty, so
/// a fresh output folder that was opened in Finder or Explorer stays usable.
pub(crate) fn check_replaceable(destination: &Path) -> Result<()> {
    let mut only_shell_metadata = true;
    for entry in fs::read_dir(destination)? {
        let name = entry?.file_name();
        if !SHELL_METADATA
            .iter()
            .any(|junk| name.to_string_lossy().eq_ignore_ascii_case(junk))
        {
            only_shell_metadata = false;
            break;
        }
    }
    if only_shell_metadata || destination.join("analysis.tdf").is_file() {
        return Ok(());
    }
    Err(DnoiseError::InvalidInput(format!(
        "refusing to replace {}: it is not empty and holds no analysis.tdf, so it is \
         not a .d folder left by an earlier run; point the output somewhere else, or \
         remove that folder yourself first",
        destination.display()
    )))
}

/// Files a desktop shell writes into folders on its own, which do not make a
/// folder worth keeping.
const SHELL_METADATA: [&str; 3] = [".DS_Store", "desktop.ini", "Thumbs.db"];

/// The right to write one output, held from before the input is read until the
/// result is installed or the claim is dropped.
///
/// Claiming checks the paths and takes the output's lock. A second run on the
/// same output is refused from then on. That matters most in place: a run that
/// took the lock only after reading its input could wait out another in-place
/// run and then denoise the result a second time. Claim first, then do any work
/// that reads the input, then pass the claim to
/// [`crate::denoise_claimed`].
pub struct OutputClaim {
    destination: PathBuf,
    /// Dropping it releases the output.
    _lock: OutputLock,
    overwrite: bool,
    in_place: bool,
    seen: SeenInput,
}

/// The input folder itself, not just its path, as it was at the claim.
pub(crate) struct SeenInput {
    path: PathBuf,
    identity: Option<Identity>,
}

impl SeenInput {
    /// Fail when the path no longer names that folder: another program or run
    /// replaced it while this one was reading it.
    pub(crate) fn check(self) -> Result<()> {
        if identity(&self.path)? != self.identity {
            return Err(DnoiseError::InvalidInput(format!(
                "the input was replaced while this run was reading it: {}",
                self.path.display()
            )));
        }
        Ok(())
    }
}

impl std::fmt::Debug for OutputClaim {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OutputClaim")
            .field("input", &self.seen.path)
            .field("destination", &self.destination)
            .field("overwrite", &self.overwrite)
            .finish_non_exhaustive()
    }
}

impl OutputClaim {
    /// Claim `output` for a run that reads `input`. `overwrite` permits
    /// replacing an existing `.d` folder.
    pub fn new(input: &Path, output: &Path, overwrite: bool) -> Result<Self> {
        check_disjoint(input, output)?;
        Self::acquire(input, output, overwrite, false)
    }

    /// Claim `input` to be replaced by its own result.
    pub fn in_place(input: &Path) -> Result<Self> {
        if !input.join("analysis.tdf").is_file() {
            return Err(DnoiseError::NotADotD(input.to_owned()));
        }
        Self::acquire(input, input, true, true)
    }

    pub(crate) fn input(&self) -> &Path {
        &self.seen.path
    }
}

pub(crate) struct OutputTransaction {
    staging: TempDir,
    destination: PathBuf,
    /// Held for the whole run; dropping it releases the output.
    _lock: OutputLock,
    overwrite: bool,
    /// The resolved input, kept so the destructive step in `commit` can repeat
    /// the checks against whatever the destination resolves to by then. `None`
    /// for an in-place run, where input and output are the same folder on
    /// purpose.
    guarded_input: Option<PathBuf>,
}

impl OutputClaim {
    fn acquire(input: &Path, output: &Path, overwrite: bool, in_place: bool) -> Result<Self> {
        let destination = resolved_path(output)?;
        if destination.exists() && !overwrite {
            return Err(DnoiseError::OutputExists(destination));
        }
        if destination.exists() && !destination.is_dir() {
            return Err(DnoiseError::InvalidInput(
                "output must be a directory".into(),
            ));
        }
        if destination.exists() {
            check_replaceable(&destination)?;
        }
        let parent = destination
            .parent()
            .ok_or_else(|| DnoiseError::InvalidInput("output has no parent".into()))?;
        // Do not create arbitrary ancestor directories during a failed run.
        if !parent.is_dir() {
            return Err(DnoiseError::InvalidInput(format!(
                "output parent does not exist: {}",
                parent.display()
            )));
        }
        let mut lock_name = destination
            .file_name()
            .ok_or_else(|| DnoiseError::InvalidInput("output has no name".into()))?
            .to_os_string();
        lock_name.push(".dnoise-lock");
        let lock = parent.join(lock_name);
        let lock = OutputLock::acquire(lock)?;
        // Another run may have installed this output between the check above and
        // the lock.
        if destination.exists() && !overwrite {
            return Err(DnoiseError::OutputExists(destination));
        }
        Ok(Self {
            seen: SeenInput {
                path: input.to_owned(),
                identity: identity(input)?,
            },
            destination,
            _lock: lock,
            overwrite,
            in_place,
        })
    }
}

impl OutputTransaction {
    /// Open the temporary folder the claimed output is written to.
    pub(crate) fn begin(claim: OutputClaim) -> Result<(Self, SeenInput)> {
        let parent = claim.destination.parent().expect("checked by the claim");
        let staging = Builder::new().prefix(".dnoise-stage-").tempdir_in(parent)?;
        let guarded_input = if claim.in_place {
            None
        } else {
            Some(resolved_path(&claim.seen.path)?)
        };
        let tx = Self {
            staging,
            destination: claim.destination,
            _lock: claim._lock,
            overwrite: claim.overwrite,
            guarded_input,
        };
        Ok((tx, claim.seen))
    }

    pub(crate) fn path(&self) -> &Path {
        self.staging.path()
    }

    pub(crate) fn commit(self) -> Result<()> {
        self.commit_with(|a, b| fs::rename(a, b))
    }

    fn commit_with(
        self,
        mut rename: impl FnMut(&Path, &Path) -> std::io::Result<()>,
    ) -> Result<()> {
        let mut backup = None;
        if self.destination.exists() {
            if !self.overwrite {
                return Err(DnoiseError::OutputExists(self.destination.clone()));
            }
            // The run took minutes, so repeat both checks at the one moment
            // that is destructive: the destination may have been replaced by an
            // alias of the input, or by a folder that is not a .d, since begin.
            if let Some(input) = &self.guarded_input {
                check_not_aliased(input, &self.destination)?;
            }
            check_replaceable(&self.destination)?;
            let dir = Builder::new()
                .prefix(".dnoise-backup-")
                .tempdir_in(self.destination.parent().unwrap())?;
            rename(&self.destination, &dir.path().join("original"))?;
            // From this point on Drop must never delete the original on errors.
            backup = Some(dir.keep());
        }
        if let Err(error) = rename(self.path(), &self.destination) {
            if let Some(backup) = &backup {
                if let Err(restore) = rename(&backup.join("original"), &self.destination) {
                    return Err(DnoiseError::Recovery(format!(
                        "install failed: {error}; restore failed: {restore}; original preserved at {}",
                        backup.join("original").display()
                    )));
                }
                let _ = fs::remove_dir(backup);
            }
            let recovery = if backup.is_some() {
                "existing output restored"
            } else {
                "no existing output was replaced"
            };
            return Err(DnoiseError::Recovery(format!(
                "install failed: {error}; {recovery}"
            )));
        }
        if let Some(backup) = backup
            && let Err(e) = fs::remove_dir_all(&backup)
        {
            tracing::warn!(path = %backup.display(), "output installed; backup cleanup failed: {e}");
        }
        Ok(())
    }
}

/// Looks at the lock path before giving up, 5 ms apart.
const LOCK_ATTEMPTS: usize = 40;

/// One run per output. The operating system holds the lock on the open file
/// and drops it when the process ends, however it ends, so a lock file left by
/// a killed run does not block the next one.
struct OutputLock {
    path: PathBuf,
    _file: File,
}

impl OutputLock {
    fn acquire(path: PathBuf) -> Result<Self> {
        let refuse = |why: &dyn std::fmt::Display| {
            DnoiseError::InvalidInput(format!(
                "cannot acquire output lock {}: {why}",
                path.display()
            ))
        };
        // Finding the file gone or replaced means another run just finished, so
        // look again, but not forever: something that is not a lock (a dangling
        // link, say) can look like that every time.
        for attempt in 0..LOCK_ATTEMPTS {
            if attempt > 0 {
                std::thread::sleep(std::time::Duration::from_millis(5));
            }
            let open = OpenOptions::new().write(true).create_new(true).open(&path);
            let (file, created) = match open {
                Ok(file) => (file, true),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    match OpenOptions::new().write(true).open(&path) {
                        Ok(file) => (file, false),
                        // Its owner finished in between.
                        Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
                        Err(e) => return Err(refuse(&e)),
                    }
                }
                Err(e) => return Err(refuse(&e)),
            };
            match file.try_lock() {
                // The owner removes the file before it lets go of the lock, so
                // the lock just taken may be on a file that is already gone
                // while another run locks a new one. Only the file at the path
                // counts.
                Ok(()) if !is_file_at(&file, &path)? => continue,
                Ok(()) => {}
                Err(TryLockError::WouldBlock) => {
                    return Err(refuse(&"another dnoise run is writing this output"));
                }
                // No lock support on this file system: the file's existence is
                // the lock, and a leftover one cannot be told from a live one.
                Err(TryLockError::Error(_)) if created => {}
                Err(TryLockError::Error(e)) => {
                    return Err(refuse(&format!(
                        "the file exists and this file system cannot say whether its run is \
                         still alive ({e}); if that run crashed, inspect its temporary/backup \
                         folders, then remove the lock"
                    )));
                }
            }
            if !created {
                tracing::warn!(
                    lock = %path.display(),
                    "an earlier run on this output was killed before it could clean up; any \
                     .dnoise-stage-* or .dnoise-backup-* folder it left beside the output is \
                     not removed (a backup folder holds the replaced original)"
                );
            }
            return Ok(Self { path, _file: file });
        }
        Err(refuse(
            &"something is at that path but it cannot be opened as a lock file; inspect it and \
              any .dnoise-stage-* or .dnoise-backup-* folder beside it, then remove it",
        ))
    }
}

impl Drop for OutputLock {
    fn drop(&mut self) {
        // Runs before the file closes, that is, while the lock is still held.
        let _ = fs::remove_file(&self.path);
    }
}

/// Whether `path` still names the open `file`.
#[cfg(unix)]
fn is_file_at(file: &File, path: &Path) -> Result<bool> {
    use std::os::unix::fs::MetadataExt;
    let meta = file.metadata()?;
    Ok(identity(path)? == Some((meta.dev(), meta.ino())))
}

#[cfg(not(unix))]
fn is_file_at(file: &File, path: &Path) -> Result<bool> {
    let handle = same_file::Handle::from_file(file.try_clone()?)?;
    Ok(identity(path)? == Some(handle))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn begin(input: &Path, output: &Path) -> Result<OutputTransaction> {
        OutputTransaction::begin(OutputClaim::new(input, output, true)?).map(|(tx, _)| tx)
    }
    fn setup() -> (TempDir, PathBuf, PathBuf) {
        let root = tempfile::tempdir().unwrap();
        let input = root.path().join("input.d");
        let output = root.path().join("output.d");
        fs::create_dir(&input).unwrap();
        fs::create_dir(&output).unwrap();
        // A replaceable destination is empty or holds analysis.tdf. These
        // fixtures stand in for a previous run's output.
        fs::write(output.join("analysis.tdf"), b"tdf").unwrap();
        fs::write(output.join("original"), b"keep").unwrap();
        (root, input, output)
    }
    #[test]
    fn rejects_equal_nested_and_ancestor_paths() {
        let (_root, input, _) = setup();
        for output in [
            input.clone(),
            input.join("nested.d"),
            input.parent().unwrap().to_owned(),
        ] {
            assert!(check_disjoint(&input, &output).is_err());
        }
    }
    #[test]
    fn resolves_canonical_paths_and_missing_children() {
        let (_root, input, _) = setup();
        let canonical = input.canonicalize().unwrap();
        assert_eq!(resolved_path(&canonical).unwrap(), canonical);
        assert_eq!(
            resolved_path(&canonical.join("missing.d")).unwrap(),
            canonical.join("missing.d")
        );
        assert!(check_disjoint(&input, &canonical.join("missing.d")).is_err());
    }
    #[test]
    fn failed_run_preserves_output_and_releases_lock() {
        let (_root, input, output) = setup();
        let tx = begin(&input, &output).unwrap();
        fs::write(tx.path().join("partial"), b"partial").unwrap();
        assert!(begin(&input, &output).is_err());
        let staging = tx.path().to_owned();
        drop(tx);
        assert!(!staging.exists());
        assert_eq!(fs::read(output.join("original")).unwrap(), b"keep");
        assert!(begin(&input, &output).is_ok());
    }
    /// A killed run leaves its lock file behind but not the lock.
    #[test]
    fn leftover_lock_file_does_not_block_and_a_live_lock_does() {
        let (root, input, output) = setup();
        let lock = root.path().join("output.d.dnoise-lock");
        fs::write(&lock, b"").unwrap();
        let tx = begin(&input, &output).unwrap();
        let error = begin(&input, &output).err().unwrap();
        assert!(error.to_string().contains("another dnoise run"), "{error}");
        // The refused run must not take the live run's lock file with it.
        assert!(lock.exists());
        drop(tx);
        assert!(!lock.exists());
    }

    /// Many runs racing for one output: never two owners at a time.
    #[test]
    fn lock_has_one_owner_under_contention() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let root = tempfile::tempdir().unwrap();
        let path = root.path().join("x.dnoise-lock");
        let owners = AtomicUsize::new(0);
        let taken = AtomicUsize::new(0);
        std::thread::scope(|s| {
            for _ in 0..8 {
                s.spawn(|| {
                    for _ in 0..500 {
                        if let Ok(lock) = OutputLock::acquire(path.clone()) {
                            assert_eq!(owners.fetch_add(1, Ordering::SeqCst), 0);
                            taken.fetch_add(1, Ordering::SeqCst);
                            std::thread::yield_now();
                            owners.fetch_sub(1, Ordering::SeqCst);
                            drop(lock);
                        }
                    }
                });
            }
        });
        assert!(taken.load(Ordering::SeqCst) > 0);
        assert!(!path.exists());
    }

    /// Not a lock file, and never one: refuse instead of looking forever.
    #[cfg(unix)]
    #[test]
    fn dangling_link_at_the_lock_path_is_refused() {
        let (root, input, output) = setup();
        let lock = root.path().join("output.d.dnoise-lock");
        std::os::unix::fs::symlink(root.path().join("nowhere"), &lock).unwrap();
        let error = begin(&input, &output).err().unwrap();
        assert!(error.to_string().contains("then remove it"), "{error}");
        fs::remove_file(&lock).unwrap();
        assert!(begin(&input, &output).is_ok());
    }

    #[test]
    fn claim_notices_a_replaced_input() {
        let (root, input, output) = setup();
        let seen = || OutputClaim::new(&input, &output, true).unwrap().seen;
        seen().check().unwrap();
        let (gone, replaced) = (seen(), seen());
        fs::rename(&input, root.path().join("moved")).unwrap();
        assert!(gone.check().is_err());
        fs::create_dir(&input).unwrap();
        assert!(replaced.check().is_err());
    }

    #[test]
    fn failed_install_restores_original() {
        let (_root, input, output) = setup();
        let tx = begin(&input, &output).unwrap();
        let stage = tx.path().to_owned();
        let result = tx.commit_with(|a, b| {
            if a == stage {
                Err(std::io::Error::other("injected install failure"))
            } else {
                fs::rename(a, b)
            }
        });
        assert!(result.is_err());
        assert_eq!(fs::read(output.join("original")).unwrap(), b"keep");
    }
    #[test]
    fn failed_restore_keeps_backup_and_reports_location() {
        let (root, input, output) = setup();
        let tx = begin(&input, &output).unwrap();
        let mut calls = 0;
        let error = tx
            .commit_with(|a, b| {
                calls += 1;
                if calls > 1 {
                    Err(std::io::Error::other("injected failure"))
                } else {
                    fs::rename(a, b)
                }
            })
            .unwrap_err();
        assert!(error.to_string().contains("original preserved at"));
        let backup = fs::read_dir(root.path())
            .unwrap()
            .flatten()
            .find(|e| {
                e.file_name()
                    .to_string_lossy()
                    .starts_with(".dnoise-backup-")
            })
            .unwrap();
        assert_eq!(
            fs::read(backup.path().join("original/original")).unwrap(),
            b"keep"
        );
    }
    /// `--force` once moved any existing directory aside and deleted it, so an
    /// output path that pointed at an ordinary folder destroyed it.
    #[test]
    fn force_refuses_a_destination_that_is_not_a_d_folder() {
        let (root, input, _) = setup();
        let destination = root.path().join("notes");
        fs::create_dir(&destination).unwrap();
        fs::write(destination.join("thesis.txt"), b"irreplaceable").unwrap();
        let error = begin(&input, &destination).err().unwrap();
        assert!(
            error.to_string().contains("holds no analysis.tdf"),
            "{error}"
        );
        assert_eq!(
            fs::read(destination.join("thesis.txt")).unwrap(),
            b"irreplaceable"
        );
        // An empty folder and a previous .d output are both replaceable.
        fs::remove_file(destination.join("thesis.txt")).unwrap();
        assert!(begin(&input, &destination).is_ok());
        fs::write(destination.join("analysis.tdf"), b"tdf").unwrap();
        fs::write(destination.join("analysis.tdf_bin"), b"bin").unwrap();
        assert!(begin(&input, &destination).is_ok());
    }

    /// The destination can become unreplaceable while the run is in progress,
    /// and commit is the step that deletes it.
    #[test]
    fn commit_refuses_a_destination_that_stopped_being_a_d_folder() {
        let (_root, input, output) = setup();
        let tx = begin(&input, &output).unwrap();
        fs::remove_file(output.join("analysis.tdf")).unwrap();
        let error = tx.commit().unwrap_err();
        assert!(
            error.to_string().contains("holds no analysis.tdf"),
            "{error}"
        );
        assert_eq!(fs::read(output.join("original")).unwrap(), b"keep");
    }

    /// Two paths can reach one directory through a bind mount or a substituted
    /// drive and still canonicalize differently, so the path comparison passes
    /// and the install deletes the input. A directory bind mount needs root, so
    /// the always-on case here is a hard-linked file, which has the same shape:
    /// one inode, two paths, neither a prefix of the other.
    #[cfg(unix)]
    #[test]
    fn rejects_same_file_reached_by_two_paths() {
        let (root, _, _) = setup();
        let one = root.path().join("one.json");
        let two = root.path().join("two.json");
        fs::write(&one, b"{}").unwrap();
        fs::hard_link(&one, &two).unwrap();
        assert_ne!(one.canonicalize().unwrap(), two.canonicalize().unwrap());
        for (a, b) in [(&one, &two), (&two, &one)] {
            let error = check_disjoint(a, b).unwrap_err();
            assert!(
                error.to_string().contains("the same file on disk"),
                "{error}"
            );
        }
        // A distinct file with the same contents is not an alias.
        let other = root.path().join("other.json");
        fs::write(&other, b"{}").unwrap();
        assert!(check_disjoint(&one, &other).is_ok());
    }

    #[cfg(unix)]
    #[test]
    fn identity_is_none_for_a_missing_path_and_equal_through_an_alias() {
        let (root, input, _) = setup();
        let one = root.path().join("one.json");
        let two = root.path().join("two.json");
        fs::write(&one, b"{}").unwrap();
        fs::hard_link(&one, &two).unwrap();
        assert_eq!(identity(&one).unwrap(), identity(&two).unwrap());
        assert_ne!(identity(&one).unwrap(), identity(&input).unwrap());
        assert!(identity(&root.path().join("missing")).unwrap().is_none());
    }

    /// Opening a path to learn its identity needs read permission, so an
    /// unreadable alias used to come back unknown and skip the check.
    #[cfg(unix)]
    #[test]
    fn rejects_an_alias_the_user_may_not_read() {
        use std::os::unix::fs::PermissionsExt;
        let (root, _, _) = setup();
        let one = root.path().join("one.json");
        let two = root.path().join("two.json");
        fs::write(&one, b"{}").unwrap();
        fs::hard_link(&one, &two).unwrap();
        fs::set_permissions(&one, fs::Permissions::from_mode(0o000)).unwrap();
        if fs::File::open(&one).is_ok() {
            // Running as root, where permissions do not apply.
            return;
        }
        let result = check_disjoint(&one, &two);
        fs::set_permissions(&one, fs::Permissions::from_mode(0o644)).unwrap();
        let error = result.unwrap_err();
        assert!(
            error.to_string().contains("the same file on disk"),
            "{error}"
        );
    }

    /// Opening a FIFO for reading blocks until a writer appears, so an existing
    /// FIFO at `--report` used to hang the run before its "already exists" error.
    #[cfg(unix)]
    #[test]
    fn identity_of_a_fifo_does_not_block() {
        let (root, input, _) = setup();
        let fifo = root.path().join("report.fifo");
        let made = std::process::Command::new("mkfifo")
            .arg(&fifo)
            .status()
            .unwrap();
        assert!(made.success());
        let (send, receive) = std::sync::mpsc::channel();
        std::thread::spawn(move || send.send(check_disjoint(&input, &fifo).is_ok()));
        let finished = receive.recv_timeout(std::time::Duration::from_secs(10));
        assert_eq!(finished, Ok(true), "check_disjoint blocked on a FIFO");
    }

    /// Finder and Explorer drop metadata files into any folder they show, and a
    /// fresh output folder holding only those is still an empty one.
    #[test]
    fn shell_metadata_alone_does_not_make_a_folder_unreplaceable() {
        let (root, input, _) = setup();
        let destination = root.path().join("fresh.d");
        fs::create_dir(&destination).unwrap();
        for junk in [".DS_Store", "desktop.ini", "thumbs.db"] {
            fs::write(destination.join(junk), b"").unwrap();
        }
        assert!(check_replaceable(&destination).is_ok());
        assert!(begin(&input, &destination).is_ok());
        fs::write(destination.join("notes.txt"), b"keep").unwrap();
        let error = check_replaceable(&destination).unwrap_err();
        assert!(
            error.to_string().contains("holds no analysis.tdf"),
            "{error}"
        );
    }

    /// Run against a real directory alias (the one on this machine is
    /// `/mnt/data/Data` and `~/Data`):
    /// `DNOISE_ALIAS_A=/mnt/data/Data DNOISE_ALIAS_B=$HOME/Data cargo test -- --ignored`
    #[test]
    #[ignore = "needs two paths that are the same directory, e.g. a bind mount"]
    fn rejects_a_real_directory_alias() {
        let (a, b) = match (
            std::env::var_os("DNOISE_ALIAS_A"),
            std::env::var_os("DNOISE_ALIAS_B"),
        ) {
            (Some(a), Some(b)) => (PathBuf::from(a), PathBuf::from(b)),
            _ => panic!("set DNOISE_ALIAS_A and DNOISE_ALIAS_B to two paths of one directory"),
        };
        assert_ne!(
            a.canonicalize().unwrap(),
            b.canonicalize().unwrap(),
            "the two paths canonicalize the same, so this is not the aliasing case"
        );
        // The same directory as input and as output.
        let error = check_disjoint(&a, &b).unwrap_err();
        assert!(
            error.to_string().contains("the same file on disk"),
            "{error}"
        );
        // An output that does not exist yet, under an aliased ancestor.
        let nested = check_disjoint(&a, &b.join("output.d")).unwrap_err();
        assert!(
            nested.to_string().contains("the same file on disk"),
            "{nested}"
        );
        // An input under one path, the output folder holding it under the other.
        let parent = check_disjoint(&a.join("run.d"), &b).unwrap_err();
        assert!(
            parent.to_string().contains("the same file on disk"),
            "{parent}"
        );
    }

    #[cfg(unix)]
    #[test]
    fn rejects_symlink_alias_and_normalizes_missing_suffix() {
        let (root, input, _) = setup();
        let alias = root.path().join("alias");
        std::os::unix::fs::symlink(&input, &alias).unwrap();
        assert!(check_disjoint(&input, &alias).is_err());
        assert!(check_disjoint(&input, &alias.join("new.d")).is_err());
    }
}
