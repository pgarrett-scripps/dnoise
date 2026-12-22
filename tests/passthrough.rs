//! MS/MS frames no stage touches keep their stored record.
mod common;
use dnoise::codec::decode_frame_type2;
use dnoise::{CropParams, FilterParams, RunOptions, Stages, denoise_with_options};
use rusqlite::Connection;
use std::path::Path;

fn record(d: &Path, id: i64) -> Vec<u8> {
    let db = Connection::open(d.join("analysis.tdf")).unwrap();
    let at: i64 = db
        .query_row("SELECT TimsId FROM Frames WHERE Id=?1", [id], |r| r.get(0))
        .unwrap();
    let bin = std::fs::read(d.join("analysis.tdf_bin")).unwrap();
    let at = at as usize;
    let len = u32::from_le_bytes(bin[at..at + 4].try_into().unwrap()) as usize;
    bin[at..at + len].to_vec()
}

/// Append a record holding frame 2's data under another compression and point
/// frame 2 at it.
fn recompress_frame_2(d: &Path, compress: impl Fn(&[u8]) -> Vec<u8>) -> Vec<u8> {
    let old = record(d, 2);
    let payload = compress(&zstd::decode_all(&old[8..]).unwrap());
    let mut new = ((payload.len() + 8) as u32).to_le_bytes().to_vec();
    new.extend_from_slice(&old[4..8]);
    new.extend_from_slice(&payload);
    let path = d.join("analysis.tdf_bin");
    let mut bin = std::fs::read(&path).unwrap();
    let at = bin.len() as i64;
    bin.extend_from_slice(&new);
    std::fs::write(&path, bin).unwrap();
    Connection::open(d.join("analysis.tdf"))
        .unwrap()
        .execute("UPDATE Frames SET TimsId=?1 WHERE Id=2", [at])
        .unwrap();
    new
}

fn run(input: &Path, output: &Path, options: &RunOptions) -> dnoise::Result<()> {
    let (params, stages) = (FilterParams::default(), Stages::default());
    denoise_with_options(input, output, &params, &stages, options, |_| {}).map(|_| ())
}

#[test]
fn untouched_msms_record_is_copied_and_a_cropped_one_is_not() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "in.d", false);
    // A checksum, which the encoder does not write, tells a copy from a re-encode.
    let stored = recompress_frame_2(&input, |b| {
        let mut z = zstd::bulk::Compressor::new(1).unwrap();
        z.include_checksum(true).unwrap();
        z.compress(b).unwrap()
    });
    let out = root.path().join("out.d");
    run(&input, &out, &RunOptions::default()).unwrap();
    assert_eq!(record(&out, 2), stored);

    let crop = CropParams {
        min_intensity: Some(50),
        ..Default::default()
    };
    let options = RunOptions {
        crop: Some(&crop),
        ..Default::default()
    };
    let out = root.path().join("cropped.d");
    run(&input, &out, &options).unwrap();
    let (_, points) = decode_frame_type2(&record(&out, 2)).unwrap();
    assert_eq!(points.len(), 8);
}

/// Bruker's reader rejects a zstd frame that does not state its size, so such a
/// record is still written anew.
#[test]
fn msms_record_without_a_content_size_is_encoded_again() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "in.d", false);
    let stored = recompress_frame_2(&input, |b| zstd::stream::encode_all(b, 1).unwrap());
    let size = |r: &[u8]| zstd::zstd_safe::get_frame_content_size(&r[8..]).unwrap();
    assert_eq!(size(&stored), None);
    let out = root.path().join("out.d");
    run(&input, &out, &RunOptions::default()).unwrap();
    let written = record(&out, 2);
    assert!(size(&written).is_some());
    assert_eq!(
        decode_frame_type2(&written).unwrap(),
        decode_frame_type2(&stored).unwrap()
    );
}

/// Skipping validation does not let a damaged MS/MS frame through.
#[test]
fn damaged_msms_frame_fails_without_validation_too() {
    let root = tempfile::tempdir().unwrap();
    let input = common::fixture(root.path(), "in.d", false);
    recompress_frame_2(&input, |b| {
        let mut z = zstd::bulk::compress(b, 1).unwrap();
        let n = z.len();
        z[n / 2..].fill(0xFF);
        z
    });
    let options = RunOptions {
        skip_validation: true,
        ..Default::default()
    };
    let out = root.path().join("out.d");
    let error = run(&input, &out, &options).unwrap_err();
    assert!(
        matches!(error, dnoise::DnoiseError::FrameRead { index: 1, .. }),
        "{error}"
    );
    assert!(!out.exists());
}
