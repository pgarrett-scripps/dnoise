//! Ctrl-C and a hard kill, on real child processes.
#![cfg(all(unix, feature = "cli"))]
mod common;
use std::os::unix::process::{CommandExt, ExitStatusExt};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant};

fn cli() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_dnoise"));
    // A test runner started in the background may ignore SIGINT, which a child
    // inherits; dnoise respects that, so restore the default here.
    unsafe {
        c.pre_exec(|| {
            libc::signal(libc::SIGINT, libc::SIG_DFL);
            Ok(())
        });
    }
    c.stdout(Stdio::piped()).stderr(Stdio::piped());
    c
}

/// Slow enough (many seconds on one thread) to be interrupted part-way.
fn slow_input(root: &Path, name: &str) -> PathBuf {
    common::ms1_run(root, name, 4000, |_| slow_points())
}

fn slow_points() -> Vec<(u32, u32, u32)> {
    (0..6400u32)
        .map(|k| (k % 64, 1000 + (k / 64) * 37 + (k % 5), 10 + k % 90))
        .collect()
}

fn config(root: &Path) -> PathBuf {
    let path = root.join("c.toml");
    std::fs::write(
        &path,
        "threads = 1\nframe_batch_size = 4\nskip_validation = true\n",
    )
    .unwrap();
    path
}

fn leftovers(root: &Path) -> Vec<String> {
    std::fs::read_dir(root)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .filter(|n| n.contains(".dnoise-"))
        .collect()
}

/// Wait until frames are being written, then send `signal`.
fn signal_mid_run(child: &mut Child, root: &Path, signal: i32) {
    let deadline = Instant::now() + Duration::from_secs(120);
    let writing = || {
        leftovers(root).iter().any(|n| {
            std::fs::metadata(root.join(n).join("analysis.tdf_bin")).is_ok_and(|m| m.len() > 0)
        })
    };
    while !writing() {
        assert!(child.try_wait().unwrap().is_none(), "finished too early");
        assert!(Instant::now() < deadline, "never started writing");
        std::thread::sleep(Duration::from_millis(5));
    }
    assert_eq!(unsafe { libc::kill(child.id() as i32, signal) }, 0);
}

#[test]
fn ctrl_c_cleans_up_keeps_existing_output_and_the_rerun_works() {
    let root = tempfile::tempdir().unwrap();
    let input = slow_input(root.path(), "in.d");
    let before = std::fs::read(input.join("analysis.tdf_bin")).unwrap();
    let output = root.path().join("out.d");
    std::fs::create_dir(&output).unwrap();
    std::fs::write(output.join("analysis.tdf"), b"previous").unwrap();
    let config = config(root.path());
    let run = || {
        let mut c = cli();
        c.arg(&input).arg(&output).arg("--force");
        c.arg("--config").arg(&config);
        c
    };
    let mut child = run().spawn().unwrap();
    signal_mid_run(&mut child, root.path(), libc::SIGINT);
    let result = child.wait_with_output().unwrap();
    let err = String::from_utf8_lossy(&result.stderr);
    assert_eq!(result.status.code(), Some(130), "{err}");
    assert_eq!(leftovers(root.path()), Vec::<String>::new());
    assert_eq!(
        std::fs::read(output.join("analysis.tdf")).unwrap(),
        b"previous"
    );
    assert!(std::fs::read(input.join("analysis.tdf_bin")).unwrap() == before);

    // The same output again, from a small input to keep the test short.
    let quick = common::fixture(root.path(), "quick.d", false);
    let result = cli()
        .arg(&quick)
        .arg(&output)
        .arg("--force")
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{err}");
    assert_eq!(leftovers(root.path()), Vec::<String>::new());
}

#[test]
fn a_killed_run_does_not_block_the_next_one() {
    let root = tempfile::tempdir().unwrap();
    let input = slow_input(root.path(), "in.d");
    let output = root.path().join("out.d");
    let config = config(root.path());
    let run = || {
        let mut c = cli();
        c.arg(&input).arg(&output).arg("--config").arg(&config);
        c
    };
    let mut child = run().spawn().unwrap();
    signal_mid_run(&mut child, root.path(), 0);
    // While it lives, a second run on the same output is refused.
    let second = run().output().unwrap();
    let err = String::from_utf8_lossy(&second.stderr);
    assert!(!second.status.success());
    assert!(err.contains("another dnoise run"), "{err}");
    child.kill().unwrap();
    assert_eq!(child.wait().unwrap().signal(), Some(libc::SIGKILL));
    assert!(root.path().join("out.d.dnoise-lock").exists());

    // The same output again, from a small input to keep the test short.
    let quick = common::fixture(root.path(), "quick.d", false);
    let result = cli()
        .arg(&quick)
        .arg(&output)
        .arg("--force")
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{err}");
    assert!(err.contains("was killed before it could clean up"), "{err}");
    assert!(!root.path().join("out.d.dnoise-lock").exists());
}

#[test]
fn ctrl_c_stops_a_batch_before_the_next_job() {
    let root = tempfile::tempdir().unwrap();
    let slow = slow_input(root.path(), "slow.d");
    let quick = common::fixture(root.path(), "quick.d", false);
    let config = serde_json::json!({"threads":1,"frame_batch_size":4,"skip_validation":true});
    let manifest = root.path().join("m.json");
    std::fs::write(
        &manifest,
        serde_json::json!({"schema_version":1,"jobs":[
            {"input":slow,"output":root.path().join("a_out.d"),"config":config},
            {"input":quick,"output":root.path().join("b_out.d")},
        ]})
        .to_string(),
    )
    .unwrap();
    let mut child = cli().arg("batch").arg(&manifest).spawn().unwrap();
    signal_mid_run(&mut child, root.path(), libc::SIGINT);
    let result = child.wait_with_output().unwrap();
    assert_eq!(result.status.code(), Some(130));
    let value: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(value["failures"], 2);
    assert_eq!(value["jobs"][0]["error"], "cancelled");
    assert_eq!(value["jobs"][1]["error"], "not started: interrupted");
    assert!(!root.path().join("a_out.d").exists());
    assert!(!root.path().join("b_out.d").exists());
    assert_eq!(leftovers(root.path()), Vec::<String>::new());
}

/// Two in-place runs at once: the second must not wait out the first and then
/// denoise its result.
#[test]
fn a_second_in_place_run_is_refused_before_it_reads_the_input() {
    let root = tempfile::tempdir().unwrap();
    let input = common::ms1_run(root.path(), "in.d", 800, |_| slow_points());
    let config = config(root.path());
    let mut first = cli()
        .arg(&input)
        .arg("--in-place")
        .arg("--config")
        .arg(&config)
        .spawn()
        .unwrap();
    signal_mid_run(&mut first, root.path(), 0);
    for extra in [&[][..], &["--auto"][..]] {
        let second = cli()
            .arg(&input)
            .arg("--in-place")
            .args(extra)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&second.stderr);
        assert!(!second.status.success());
        assert!(err.contains("another dnoise run"), "{err}");
        assert!(!err.contains("auto: estimating"), "{err}");
    }
    let result = first.wait_with_output().unwrap();
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{err}");
    let history = dnoise::provenance::read(&input).unwrap().unwrap();
    assert_eq!(history["history"].as_array().unwrap().len(), 1);
    assert_eq!(leftovers(root.path()), Vec::<String>::new());
}

#[test]
fn ctrl_c_during_the_auto_estimate_stops_it() {
    use std::io::{BufRead, BufReader, Read};
    let root = tempfile::tempdir().unwrap();
    // Big frames: the estimate takes seconds on one thread in any build.
    let points: Vec<_> = (0..96_000u32)
        .map(|k| (k % 64, 1000 + (k / 64) * 37 + (k % 5), 10 + k % 90))
        .collect();
    let input = common::ms1_run(root.path(), "in.d", 100, |_| points.clone());
    let output = root.path().join("out.d");
    let mut child = cli()
        .arg(&input)
        .arg(&output)
        .args(["--auto", "--threads", "1"])
        .spawn()
        .unwrap();
    let mut stderr = BufReader::new(child.stderr.take().unwrap());
    let mut line = String::new();
    while !line.contains("auto: estimating") {
        line.clear();
        assert!(stderr.read_line(&mut line).unwrap() > 0, "no estimate");
    }
    assert_eq!(unsafe { libc::kill(child.id() as i32, libc::SIGINT) }, 0);
    let mut rest = String::new();
    stderr.read_to_string(&mut rest).unwrap();
    assert_eq!(child.wait().unwrap().code(), Some(130), "{rest}");
    assert!(!rest.contains("auto: chosen"), "{rest}");
    assert!(!output.exists());
    assert_eq!(leftovers(root.path()), Vec::<String>::new());
}
