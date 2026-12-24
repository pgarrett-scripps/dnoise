//! Auto mode: opt-in flag, conflicts, fallbacks and the run record.
#![cfg(feature = "cli")]
mod common;
use std::process::Command;
fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_dnoise"))
}

fn ok(result: &std::process::Output) {
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

#[test]
fn auto_on_a_short_run_falls_back_to_the_defaults_and_records_plain_settings() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "input.d", false);
    let output = root.path().join("output.d");
    let report = root.path().join("report.json");
    let result = cli()
        .arg(&input)
        .arg(&output)
        .arg("--auto")
        .arg("--report")
        .arg(&report)
        .output()
        .unwrap();
    ok(&result);
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(err.contains("no run could be estimated"), "{err}");
    let recipe =
        dnoise::config::Config::load(&output.join(dnoise::provenance::CONFIG_NAME)).unwrap();
    assert_eq!(recipe.min_feature_length, Some(5));
    assert_eq!(recipe.max_internal_gap, Some(2));
    assert_eq!(recipe.auto, None);
    let value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&report).unwrap()).unwrap();
    assert_eq!(value["auto"]["fallback"], true);
    assert_eq!(value["auto"]["limit"], 90.0);
    assert_eq!(value["auto"]["choice"]["min_feature_length"], 5);
    assert!(value["effective_config"].get("auto").is_none());
}

#[test]
fn default_runs_carry_no_auto_keys() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "input.d", false);
    let output = root.path().join("output.d");
    ok(&cli().arg(&input).arg(&output).output().unwrap());
    let history = dnoise::provenance::read(&output).unwrap().unwrap();
    let run = &history["history"][0];
    assert!(run["effective_config"].get("auto").is_none());
    assert!(run["effective_config"].get("auto_limit").is_none());
    assert!(run.get("auto").is_none());
    let toml = std::fs::read_to_string(output.join(dnoise::provenance::CONFIG_NAME)).unwrap();
    assert!(!toml.contains("auto"));
}

#[test]
fn auto_with_an_explicit_length_or_gap_is_an_error() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "input.d", false);
    for args in [
        vec!["--auto", "--min-feature-length", "4"],
        vec!["--auto", "--max-internal-gap", "3"],
    ] {
        let output = root.path().join("rejected.d");
        let result = cli().arg(&input).arg(&output).args(&args).output().unwrap();
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("do not set either with auto"));
        assert!(!output.exists());
    }
    // The same from a config file.
    let config = root.path().join("c.toml");
    std::fs::write(&config, "auto = true\nmin_feature_length = 6\n").unwrap();
    let output = root.path().join("rejected.d");
    let result = cli()
        .arg(&input)
        .arg(&output)
        .arg("--config")
        .arg(&config)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(!output.exists());
}

#[test]
fn auto_limit_needs_auto_and_a_valid_percent() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "input.d", false);
    let output = root.path().join("rejected.d");
    let result = cli()
        .arg(&input)
        .arg(&output)
        .args(["--auto-limit", "85"])
        .output()
        .unwrap();
    assert!(!result.status.success());
    let result = cli()
        .arg(&input)
        .arg(&output)
        .args(["--auto", "--auto-limit", "150"])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("auto_limit must be in (0, 100]"));
    // A config with auto_limit but no auto is refused by resolve.
    let c = dnoise::config::Config {
        auto_limit: Some(85.0),
        ..Default::default()
    };
    assert!(c.resolve(&input).is_err());
    let c = dnoise::config::Config {
        auto: Some(true),
        ..Default::default()
    };
    assert!(c.resolve(&input).is_err());
}

#[test]
fn batch_auto_jobs_share_one_setting_and_one_limit() {
    let root = tempfile::tempdir().unwrap();
    let a = common::fixture(root.path(), "a.d", false);
    let b = common::fixture(root.path(), "b.d", true);
    let manifest = root.path().join("m.json");
    let write = |la: f64, lb: f64| {
        std::fs::write(
            &manifest,
            serde_json::json!({"schema_version":1,"jobs":[
                {"input":a,"output":root.path().join("a_out.d"),"config":{"auto":true,"auto_limit":la}},
                {"input":b,"output":root.path().join("b_out.d"),"config":{"auto":true,"auto_limit":lb}},
            ]})
            .to_string(),
        )
        .unwrap();
    };
    write(90.0, 85.0);
    let result = cli().arg("batch").arg(&manifest).output().unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("must share auto_limit"));
    assert!(!root.path().join("a_out.d").exists());
    write(90.0, 90.0);
    let result = cli().arg("batch").arg(&manifest).output().unwrap();
    ok(&result);
    let value: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(value["auto"]["fallback"], true);
    assert_eq!(value["auto"]["skipped"].as_array().unwrap().len(), 2);
    for out in ["a_out.d", "b_out.d"] {
        let recipe = dnoise::config::Config::load(
            &root.path().join(out).join(dnoise::provenance::CONFIG_NAME),
        )
        .unwrap();
        assert_eq!(recipe.min_feature_length, Some(5));
        assert_eq!(recipe.max_internal_gap, Some(2));
    }
}

/// 130 MS1 frames one second apart. Streaks of 3 and 9 scans repeat for 10
/// frames, then move, so a point repeats in the next frame but not 40 s away.
/// Single points scattered at random are the noise.
fn repeated_signal(root: &std::path::Path, name: &str) -> std::path::PathBuf {
    common::ms1_run(root, name, 130, |i| {
        let mut x = (i as u64 / 10 + 1) * 7919;
        let next = |seed: &mut u64| {
            *seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (*seed >> 33) as u32
        };
        let mut p = std::collections::BTreeMap::new();
        for k in 0..120 {
            let len = if k % 3 == 0 { 3 } else { 9 };
            let (scan, tof) = (next(&mut x) % 50, 100 + next(&mut x) % 90_000);
            for s in scan..scan + len {
                p.insert((s, tof), 100);
            }
        }
        let mut y = i as u64 * 104_729 + 13;
        for _ in 0..600 {
            p.insert((next(&mut y) % 64, 100 + next(&mut y) % 90_000), 20);
        }
        p.into_iter().map(|((s, t), v)| (s, t, v)).collect()
    })
}

#[test]
fn auto_picks_a_setting_that_plain_flags_reproduce() {
    let root = tempfile::tempdir().unwrap();
    let input = repeated_signal(root.path(), "in.d");
    let output = root.path().join("auto.d");
    let report = root.path().join("r.json");
    ok(&cli()
        .arg(&input)
        .arg(&output)
        .args(["--auto", "--report"])
        .arg(&report)
        .output()
        .unwrap());
    let value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&report).unwrap()).unwrap();
    let auto = &value["auto"];
    assert_eq!(auto["fallback"], false);
    assert_eq!(auto["runs"][0]["frames_sampled"], 40);
    assert_eq!(auto["choice"]["met_limit"], true);
    // The 3-scan streaks hold 1/7 of the repeated signal, so a 90% limit needs
    // them: length 3 is the strictest setting that keeps them.
    let (l, g) = (
        auto["choice"]["min_feature_length"].as_u64().unwrap(),
        auto["choice"]["max_internal_gap"].as_u64().unwrap(),
    );
    assert_eq!((l, g), (3, 2));
    // The rule, checked against the reported estimates.
    let rows = auto["runs"][0]["settings"].as_array().unwrap();
    assert_eq!(rows.len(), 16);
    let kept = |r: &serde_json::Value| r["kept_pct"].as_f64().unwrap();
    let best = rows
        .iter()
        .filter(|r| r["estimate"].as_f64().unwrap() >= 90.0)
        .min_by(|a, b| kept(a).total_cmp(&kept(b)))
        .unwrap();
    assert_eq!(best["min_feature_length"], l);
    assert_eq!(best["max_internal_gap"], g);
    // The run used it, and plain flags give the same file.
    let plain = root.path().join("plain.d");
    ok(&cli()
        .arg(&input)
        .arg(&plain)
        .args(["--min-feature-length", &l.to_string()])
        .args(["--max-internal-gap", &g.to_string()])
        .output()
        .unwrap());
    let default = root.path().join("default.d");
    ok(&cli().arg(&input).arg(&default).output().unwrap());
    let bin = |d: &std::path::Path| std::fs::read(d.join("analysis.tdf_bin")).unwrap();
    assert!(bin(&output) == bin(&plain));
    assert!(bin(&output) != bin(&default));
}

/// A frame no reader can decode, which only decoding notices.
fn corrupt_payloads(input: &std::path::Path) {
    let path = input.join("analysis.tdf_bin");
    let mut bytes = std::fs::read(&path).unwrap();
    let mut at = 64;
    while at < bytes.len() {
        let len = u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
        bytes[at + 8..at + len].fill(0xAA);
        at += len;
    }
    std::fs::write(&path, bytes).unwrap();
}

#[test]
fn batch_skips_an_unreadable_auto_input_and_estimates_from_the_rest() {
    let root = tempfile::tempdir().unwrap();
    let good = repeated_signal(root.path(), "good.d");
    let bad = repeated_signal(root.path(), "bad.d");
    corrupt_payloads(&bad);
    let manifest = root.path().join("m.json");
    std::fs::write(
        &manifest,
        serde_json::json!({"schema_version":1,"jobs":[
            {"input":bad,"output":root.path().join("bad_out.d"),"config":{"auto":true}},
            {"input":good,"output":root.path().join("good_out.d"),"config":{"auto":true}},
        ]})
        .to_string(),
    )
    .unwrap();
    let result = cli().arg("batch").arg(&manifest).output().unwrap();
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success());
    assert!(err.contains("auto: run not estimated"), "{err}");
    let value: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(value["failures"], 1);
    assert_eq!(value["jobs"][0]["success"], false);
    assert_eq!(value["jobs"][1]["success"], true);
    assert_eq!(value["auto"]["fallback"], false);
    assert_eq!(value["auto"]["choice"]["min_feature_length"], 3);
    assert_eq!(value["auto"]["skipped"].as_array().unwrap().len(), 1);

    // A dry run has no preflight, so a missing input gets this far too.
    std::fs::remove_dir_all(&bad).unwrap();
    let result = cli()
        .arg("batch")
        .arg(&manifest)
        .arg("--dry-run")
        .output()
        .unwrap();
    let value: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(value["failures"], 1);
    assert_eq!(value["auto"]["choice"]["min_feature_length"], 3);
}

#[test]
fn path_problems_are_reported_before_the_estimate() {
    let root = tempfile::tempdir().unwrap();
    let input = repeated_signal(root.path(), "in.d");
    let output = root.path().join("out.d");
    let report = root.path().join("r.json");
    std::fs::write(&report, b"{}").unwrap();
    std::fs::create_dir(&output).unwrap();
    let manifest = root.path().join("m.json");
    std::fs::write(
        &manifest,
        serde_json::json!({"schema_version":1,"jobs":[
            {"input":input,"output":output,"config":{"auto":true}},
        ]})
        .to_string(),
    )
    .unwrap();
    let refused = |c: &mut Command, why: &str| {
        let result = c.env("RUST_LOG", "dnoise=info").output().unwrap();
        let err = String::from_utf8_lossy(&result.stderr).into_owned();
        assert!(!result.status.success());
        assert!(err.contains(why), "{err}");
        assert!(!err.contains("auto: estimate"), "{err}");
    };
    refused(
        cli().arg(&input).arg(&output).arg("--auto"),
        "already exists",
    );
    refused(cli().arg("batch").arg(&manifest), "already exists");
    refused(
        cli()
            .arg(&input)
            .arg(root.path().join("new.d"))
            .args(["--auto", "--report"])
            .arg(&report),
        "report already exists",
    );
    refused(
        cli()
            .arg("batch")
            .arg(&manifest)
            .args(["--dry-run", "--report"])
            .arg(&report),
        "report already exists",
    );
}

#[test]
fn auto_limit_flag_works_with_auto_from_the_config_file() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "in.d", false);
    let (config, report) = (root.path().join("c.toml"), root.path().join("r.json"));
    std::fs::write(&config, "auto = true\n").unwrap();
    ok(&cli()
        .arg(&input)
        .arg(root.path().join("out.d"))
        .arg("--config")
        .arg(&config)
        .args(["--auto-limit", "80", "--report"])
        .arg(&report)
        .output()
        .unwrap());
    let value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&report).unwrap()).unwrap();
    assert_eq!(value["auto"]["limit"], 80.0);
}

fn auto_report(input: &std::path::Path, args: &[&str]) -> serde_json::Value {
    let root = tempfile::tempdir().unwrap();
    let report = root.path().join("r.json");
    ok(&cli()
        .arg(input)
        .args(["--auto", "--dry-run", "--report"])
        .arg(&report)
        .args(args)
        .output()
        .unwrap());
    let value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&report).unwrap()).unwrap();
    value["auto"].clone()
}

#[test]
fn an_rt_crop_limits_the_sampled_frames_and_other_crops_do_not() {
    let root = tempfile::tempdir().unwrap();
    let input = repeated_signal(root.path(), "in.d");
    let all = auto_report(&input, &[]);
    assert_eq!(all["runs"][0]["frames_sampled"], 40);
    // 130 frames a second apart, 40 s to the control frames: 41..=88 qualify,
    // and 60 s to 72 s leaves 13 of them.
    let cropped = auto_report(&input, &["--rt-min", "1", "--rt-max", "1.2"]);
    assert_eq!(cropped["runs"][0]["frames_sampled"], 13);
    assert_ne!(cropped["runs"][0]["settings"], all["runs"][0]["settings"]);
    // Too few frames inside: the defaults, as for a short run.
    let narrow = auto_report(&input, &["--rt-min", "1", "--rt-max", "1.1"]);
    assert_eq!(narrow["fallback"], true);
    let mz = auto_report(&input, &["--mz-min", "300", "--mz-max", "900"]);
    assert_eq!(mz["runs"], all["runs"]);
}

/// The same ppm tolerance is another TOF width on another calibration. Such
/// runs still form one dataset, each estimated with its own width.
#[test]
fn batch_auto_accepts_one_ppm_tolerance_across_calibrations() {
    let root = tempfile::tempdir().unwrap();
    let a = repeated_signal(root.path(), "a.d");
    let b = repeated_signal(root.path(), "b.d");
    rusqlite::Connection::open(b.join("analysis.tdf"))
        .unwrap()
        .execute(
            "UPDATE GlobalMetadata SET Value='400000' WHERE Key='DigitizerNumSamples'",
            [],
        )
        .unwrap();
    let width = |d: &std::path::Path| dnoise::tof_half_width_for_ppm(d, 40.0, None).unwrap();
    assert_ne!(width(&a), width(&b));
    let manifest = root.path().join("m.json");
    let write = |ppm_b: f64| {
        std::fs::write(
            &manifest,
            serde_json::json!({"schema_version":1,"jobs":[
                {"input":a,"output":root.path().join("a_out.d"),"config":{"auto":true,"mz_ppm":40.0}},
                {"input":b,"output":root.path().join("b_out.d"),"config":{"auto":true,"mz_ppm":ppm_b}},
            ]})
            .to_string(),
        )
        .unwrap();
    };
    write(40.0);
    let run = || {
        cli()
            .arg("batch")
            .arg(&manifest)
            .arg("--dry-run")
            .output()
            .unwrap()
    };
    let result = run();
    ok(&result);
    let value: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    for (i, d) in [&a, &b].into_iter().enumerate() {
        let single = auto_report(d, &["--mz-ppm", "40"]);
        assert_eq!(value["auto"]["runs"][i], single["runs"][0]);
    }
    write(41.0);
    let result = run();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("share the other filter settings"));
}

/// The shipped example config works as it is, and says what auto needs.
#[test]
fn example_config_resolves_and_blocks_auto() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("dnoise.toml");
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "in.d", false);
    let c = dnoise::config::Config::load(&path).unwrap();
    assert!(c.resolve(&input).is_ok());
    let result = cli()
        .arg(&input)
        .args(["--dry-run", "--auto", "--config"])
        .arg(&path)
        .output()
        .unwrap();
    assert!(String::from_utf8_lossy(&result.stderr).contains("do not set either with auto"));
}
