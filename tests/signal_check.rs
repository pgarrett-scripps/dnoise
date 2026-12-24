//! The warning about default settings that are too harsh for a file.
#![cfg(feature = "cli")]
mod common;
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const WARNING: &str = "the default settings would keep only about";

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_dnoise"))
}

/// 130 MS1 frames one second apart. Streaks of `len` scans repeat for 10 frames,
/// then move, so they repeat in the next frame but not 40 s away.
fn repeated(root: &Path, name: &str, len: u32) -> PathBuf {
    common::ms1_run(root, name, 130, |i| {
        let place = i as u32 / 10;
        (0..100)
            .flat_map(|k| {
                let tof = 500 + 900 * k + (place * 131) % 800;
                let scan = 5 + (k * 7 + place * 3) % 40;
                (scan..scan + len).map(move |s| (s, tof, 100))
            })
            .collect()
    })
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn record(d: &Path) -> Value {
    dnoise::provenance::read(d).unwrap().unwrap()["history"][0].clone()
}

#[test]
fn warns_on_short_streaks_and_never_changes_the_output() {
    let root = tempfile::tempdir().unwrap();
    let input = repeated(root.path(), "in.d", 3);
    let run = |name: &str, args: &[&str]| {
        let out = root.path().join(name);
        let o = cli().arg(&input).arg(&out).args(args).output().unwrap();
        assert!(o.status.success(), "{}", stderr(&o));
        (out, stderr(&o))
    };
    let (on, err) = run("on.d", &[]);
    assert!(err.contains(WARNING) && err.contains("Try --auto (it would pick length"));
    let history = record(&on);
    assert_eq!(history["signal_check"]["low"], true);
    assert!(
        history["signal_check"]["default_estimate"]
            .as_f64()
            .unwrap()
            < 76.0
    );
    assert!(history["warnings"].to_string().contains(WARNING));

    let (off, err) = run("off.d", &["--no-signal-check"]);
    assert!(!err.contains(WARNING));
    assert!(record(&off).get("signal_check").is_none());
    for file in ["analysis.tdf_bin", dnoise::provenance::CONFIG_NAME] {
        assert!(
            std::fs::read(on.join(file)).unwrap() == std::fs::read(off.join(file)).unwrap(),
            "{file}"
        );
    }

    // The user's own length or gap, auto mode, a crop-only run and the config key.
    let config = root.path().join("c.toml");
    std::fs::write(&config, "signal_check = false\n").unwrap();
    for (i, args) in [
        &["--min-feature-length", "5"][..],
        &["--max-internal-gap", "2"],
        &["--auto"],
        &["--crop-only", "--mz-min", "200"],
        &["--config", config.to_str().unwrap()],
    ]
    .into_iter()
    .enumerate()
    {
        let (out, err) = run(&format!("{i}.d"), args);
        assert!(!err.contains(WARNING), "{args:?}: {err}");
        assert!(record(&out).get("signal_check").is_none(), "{args:?}");
    }
}

#[test]
fn quiet_on_long_streaks_and_on_runs_without_an_estimate() {
    let root = tempfile::tempdir().unwrap();
    let long = repeated(root.path(), "long.d", 9);
    let short_run = common::fixture(root.path(), "short.d", false);
    let report = |input: &Path, name: &str| -> Value {
        let path = root.path().join(name);
        let o = cli()
            .arg(input)
            .args(["--dry-run", "--report"])
            .arg(&path)
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", stderr(&o));
        assert!(!stderr(&o).contains(WARNING));
        serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
    };
    let r = report(&long, "long.json");
    assert_eq!(r["signal_check"]["low"], false);
    assert!(!r["warnings"].to_string().contains(WARNING));
    assert!(
        report(&short_run, "short.json")
            .get("signal_check")
            .is_none()
    );
}

#[test]
fn batch_checks_each_job_on_its_own() {
    let root = tempfile::tempdir().unwrap();
    let low = repeated(root.path(), "low.d", 3);
    let good = repeated(root.path(), "good.d", 9);
    let manifest = root.path().join("m.json");
    let out = |n: &str| root.path().join(n);
    let jobs = json!({"schema_version":1,"jobs":[
        {"input":low,"output":out("a.d"),"config":{}},
        {"input":good,"output":out("b.d"),"config":{}},
        {"input":low,"output":out("c.d"),"config":{"signal_check":false}},
    ]});
    std::fs::write(&manifest, jobs.to_string()).unwrap();
    let o = cli().arg("batch").arg(&manifest).output().unwrap();
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(stderr(&o).matches(WARNING).count(), 1);
    assert!(stderr(&o).contains("low.d"));
    let value: Value = serde_json::from_slice(&o.stdout).unwrap();
    let low = |i: usize| &value["jobs"][i]["run"]["signal_check"]["low"];
    assert_eq!(
        (low(0), low(1), low(2)),
        (&json!(true), &json!(false), &Value::Null)
    );
}

#[test]
fn a_stop_request_ends_the_check() {
    use dnoise::config::{Config, check_signal};
    let root = tempfile::tempdir().unwrap();
    let input = repeated(root.path(), "in.d", 3);
    let config = Config::default();
    let resolved = config.resolve(&input).unwrap();
    let stop = std::sync::atomic::AtomicBool::new(true);
    assert!(matches!(
        check_signal(&input, &config, &resolved, Some(&stop)),
        Err(dnoise::DnoiseError::Cancelled)
    ));
}

/// A dense run is skipped before any frame is read, and says so without a warning.
#[test]
fn a_dense_run_is_skipped() {
    use dnoise::auto::{DENSE_MS1_POINTS, SignalCheck};
    let root = tempfile::tempdir().unwrap();
    let input = repeated(root.path(), "in.d", 3);
    let check = |points: u64| {
        rusqlite::Connection::open(input.join("analysis.tdf"))
            .unwrap()
            .execute("UPDATE Frames SET NumPeaks=?1", [points as i64])
            .unwrap();
        SignalCheck::run(&input, &Default::default(), None, None)
    };
    // At the limit it goes on to read the frames, which do not hold that many points.
    assert!(matches!(
        check(DENSE_MS1_POINTS),
        Err(dnoise::DnoiseError::FrameRead { .. })
    ));
    let dense = check(DENSE_MS1_POINTS + 1).unwrap().unwrap();
    assert!(dense.warning().is_none() && dense.auto_choice().is_none());
    assert_eq!(
        serde_json::to_value(dense).unwrap(),
        json!({"skipped": "dense file", "median_ms1_points": DENSE_MS1_POINTS + 1})
    );
}
