//! Ctrl-C for the command line: the first press asks the run to stop and clean
//! up its temporary output, a second one quits at once.
use std::sync::atomic::{AtomicBool, Ordering};

static INTERRUPTED: AtomicBool = AtomicBool::new(false);

/// Conventional exit status of a command stopped by SIGINT (128 + 2).
const EXIT_INTERRUPTED: i32 = 130;

/// Install the handler and return the token to pass to the library.
pub fn install() -> &'static AtomicBool {
    // `try_` leaves an ignored SIGINT ignored (a job a script put in the
    // background), so such a run is not stopped by a Ctrl-C meant for another.
    let handler = ctrlc::try_set_handler(|| {
        if INTERRUPTED.swap(true, Ordering::Relaxed) {
            std::process::exit(EXIT_INTERRUPTED);
        }
        eprintln!(
            "\ndnoise: stopping and removing temporary output (Ctrl-C again to quit at once)"
        );
    });
    if let Err(e) = handler {
        tracing::debug!("no Ctrl-C handler installed: {e}");
    }
    &INTERRUPTED
}

/// Whether Ctrl-C was pressed.
pub fn requested() -> bool {
    INTERRUPTED.load(Ordering::Relaxed)
}

/// Exit with the interrupted status when `result` failed because of Ctrl-C.
pub fn exit_if_cancelled(result: &anyhow::Result<()>) {
    let cancelled = result.as_ref().is_err_and(|e| {
        matches!(
            e.downcast_ref::<dnoise::DnoiseError>(),
            Some(dnoise::DnoiseError::Cancelled)
        )
    });
    if cancelled {
        eprintln!("dnoise: interrupted; no partial output was left");
        std::process::exit(EXIT_INTERRUPTED);
    }
}
