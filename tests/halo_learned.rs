//! The experimental learned halo, end to end on a synthetic run.
mod common;
use dnoise::codec::decode_frame_type2;
use dnoise::{
    CropParams, DenoiseStats, FilterParams, HaloParams, NeighborParams, RunContext, RunOptions,
    Stages, denoise_with_options,
};
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

/// TOF index of each kind of ion in the frame under test.
const HALO_OFFSET: u32 = 200;
const ELUTING: u32 = 20_000;
const LONE: u32 = 35_000;
/// The frame looked at, in the middle of the run.
const FRAME: usize = 255;

/// Bright ions, at an m/z where their isotopes are closer than the halo offset:
/// the learned halo protects isotope positions.
fn parents(i: usize) -> impl Iterator<Item = u32> {
    (0..40).map(move |k| 50_000 + k * 1000 + (i as u32 / 10 * 97) % 700)
}

/// 520 MS1 frames one second apart. Bright ions change place every 10 s and each
/// drags a weak halo 200 TOF indices behind it, too far for the box halo. While the
/// frame under test is recorded there are also a normal ion and a 3-scan streak,
/// too short for the streak filter.
fn input(root: &Path) -> PathBuf {
    common::ms1_run(root, "in.d", 520, |i| {
        let mut p = Vec::new();
        let mut streak = |tof: u32, first: u32, len: u32, intensity: u32| {
            p.extend((first..first + len).map(|s| (s, tof, intensity)));
        };
        for t in parents(i) {
            streak(t, 20, 8, 50_000);
            streak(t + HALO_OFFSET, 20, 8, 200);
        }
        if i / 10 == FRAME / 10 {
            streak(ELUTING, 10, 8, 100);
            streak(LONE, 30, 3, 100);
        }
        p
    })
}

fn tofs(d: &Path, i: usize) -> BTreeSet<u32> {
    let db = rusqlite::Connection::open(d.join("analysis.tdf")).unwrap();
    let at: i64 = db
        .query_row(
            "SELECT TimsId FROM Frames WHERE Id=?1",
            [i as i64 + 1],
            |r| r.get(0),
        )
        .unwrap();
    let bin = std::fs::read(d.join("analysis.tdf_bin")).unwrap();
    let (_, points) = decode_frame_type2(&bin[at as usize..]).unwrap();
    points.into_iter().map(|p| p.1).collect()
}

fn run(input: &Path, output: &Path, stages: &Stages, options: &RunOptions) -> DenoiseStats {
    let params = FilterParams::default();
    denoise_with_options(input, output, &params, stages, options, |_| {}).unwrap()
}

fn expected(learned: bool) -> BTreeSet<u32> {
    let mut want: BTreeSet<u32> = parents(FRAME).collect();
    want.insert(ELUTING);
    if !learned {
        want.extend(parents(FRAME).map(|t| t + HALO_OFFSET));
    }
    want
}

#[test]
fn removes_the_halo_and_nothing_else() {
    let root = tempfile::tempdir().unwrap();
    let input = input(root.path());
    let halo = HaloParams::default();
    for learned in [false, true] {
        let stages = Stages {
            halo: Some(&halo),
            halo_learned: learned,
            ..Default::default()
        };
        let out = root.path().join(format!("{learned}.d"));
        let stats = run(&input, &out, &stages, &RunOptions::default());
        assert_eq!(tofs(&out, FRAME), expected(learned), "{learned}");
        assert_eq!(stats.active_gates.halo_learned, learned);
        assert_eq!(stats.halo_learned_parents.is_some(), learned);

        // The streaming entry point gives the same points.
        let params = FilterParams::default();
        let context = RunContext::open(&input, &params, &stages).unwrap();
        let streamed = context.process(FRAME).unwrap().survivors;
        assert_eq!(
            streamed.iter().map(|p| p.1).collect::<BTreeSet<_>>(),
            tofs(&out, FRAME)
        );

        // An unused filter leaves no trace in the record.
        let record = std::fs::read_to_string(out.join(dnoise::provenance::FILE_NAME)).unwrap();
        assert_eq!(record.contains("halo_learned"), learned);
    }
}

#[test]
fn with_a_crop_and_with_ms1_neighbors() {
    let root = tempfile::tempdir().unwrap();
    let input = input(root.path());
    let halo = HaloParams::default();
    let on = Stages {
        halo: Some(&halo),
        halo_learned: true,
        ..Default::default()
    };
    let crop = CropParams {
        rt_min: Some(250.0 / 60.0),
        rt_max: Some(260.0 / 60.0),
        ..Default::default()
    };
    let options = RunOptions {
        crop: Some(&crop),
        ..Default::default()
    };
    let out = root.path().join("crop.d");
    run(&input, &out, &on, &options);
    assert_eq!(tofs(&out, FRAME), expected(true));
    assert!(tofs(&out, 100).is_empty());

    // Crop-only runs no filter.
    let options = RunOptions {
        crop: Some(&crop),
        crop_only: true,
        ..Default::default()
    };
    let out = root.path().join("crop_only.d");
    let stats = run(&input, &out, &on, &options);
    assert!(tofs(&out, FRAME).contains(&LONE));
    assert!(!stats.active_gates.halo_learned);

    let near = Stages {
        frame_half_width: 1,
        neighbors: NeighborParams::default(),
        ..on
    };
    let params = FilterParams::default();
    let out = root.path().join("refused.d");
    let options = RunOptions::default();
    let error = denoise_with_options(&input, &out, &params, &near, &options, |_| {});
    assert!(error.unwrap_err().to_string().contains("neighbor support"));
}

/// On a run with too few parent ions the box runs, and the record says so.
#[test]
fn falls_back_to_the_box_and_warns() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "in.d", false);
    let halo = HaloParams::default();
    let off = Stages {
        halo: Some(&halo),
        ..Default::default()
    };
    let on = Stages {
        halo_learned: true,
        ..off
    };
    let (a, b) = (root.path().join("off.d"), root.path().join("on.d"));
    run(&input, &a, &off, &RunOptions::default());
    let stats = run(&input, &b, &on, &RunOptions::default());
    let bin = |d: &Path| std::fs::read(d.join("analysis.tdf_bin")).unwrap();
    assert!(bin(&a) == bin(&b));
    assert_eq!(stats.halo_learned_parents, Some(0));
    let history = dnoise::provenance::read(&b).unwrap().unwrap();
    let warnings = history["history"][0]["warnings"].to_string();
    assert!(warnings.contains("too few parent ions"), "{warnings}");
}

#[cfg(feature = "cli")]
#[test]
fn flag_config_key_and_auto() {
    let root = tempfile::tempdir().unwrap();
    let input = input(root.path());
    let cli = |out: &Path, args: &[&str]| {
        let result = std::process::Command::new(env!("CARGO_BIN_EXE_dnoise"))
            .arg(&input)
            .arg(out)
            .args(args)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&result.stderr).into_owned();
        (result.status.success(), err)
    };
    let flags = ["--halo-learned"];
    let a = root.path().join("flags.d");
    let (ok, err) = cli(&a, &flags);
    assert!(ok, "{err}");
    assert_eq!(tofs(&a, FRAME), expected(true));

    // The recipe a run writes reproduces it.
    let recipe = a.join(dnoise::provenance::CONFIG_NAME);
    let b = root.path().join("recipe.d");
    let (ok, err) = cli(&b, &["--config", recipe.to_str().unwrap()]);
    assert!(ok, "{err}");
    let bin = |d: &Path| std::fs::read(d.join("analysis.tdf_bin")).unwrap();
    assert!(bin(&a) == bin(&b));

    // Auto picks the same length and gap with and without the learned halo.
    let picks = [&["--auto"][..], &[&["--auto"][..], &flags].concat()].map(|args| {
        let out = root.path().join(format!("auto{}.d", args.len()));
        let (ok, err) = cli(&out, args);
        assert!(ok, "{err}");
        let c = dnoise::config::Config::load(&out.join(dnoise::provenance::CONFIG_NAME)).unwrap();
        (c.min_feature_length, c.max_internal_gap)
    });
    assert_eq!(picks[0], picks[1]);

    let (ok, err) = cli(&root.path().join("no.d"), &["--halo-learned", "--no-halo"]);
    assert!(!ok);
    assert!(
        err.contains("halo_learned replaces the halo filter"),
        "{err}"
    );
}
