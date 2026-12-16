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
