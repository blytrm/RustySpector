//! External CLI tool discovery and startup preflight checks.
//!
//! RustySpector delegates read/contig alignment (`minimap2`), pileup/BAM
//! utilities (`samtools`), and local reassembly (`flye` in
//! `rustyspector-correct`) to battle-tested bioinformatics binaries. This
//! module resolves overrides (CLI flag -> environment variable -> `PATH`) and
//! verifies tools are runnable up front so missing dependencies fail fast with
//! actionable errors.

use std::io;
use std::path::Path;
use std::process::{Command, Stdio};

/// Resolve a binary path from (1) explicit CLI option, (2) environment
/// variable, or (3) default executable name on `PATH`.
pub fn resolve_tool(cli_override: Option<&str>, env_var: &str, default_name: &str) -> String {
    if let Some(p) = cli_override
        && !p.trim().is_empty()
    {
        return p.to_string();
    }
    if let Ok(p) = std::env::var(env_var)
        && !p.trim().is_empty()
    {
        return p;
    }
    default_name.to_string()
}

/// Resolve the minimap2 binary, defaulting to the faster **mm2-fast** build.
///
/// Order: (1) explicit `--minimap2`, (2) `INSPECTOR_MINIMAP2`, (3) unless
/// `use_stock`, an mm2-fast binary on `PATH` (`mm2-fast`, then
/// `minimap2.avx512bw`), (4) stock `minimap2` on `PATH`.
///
/// `use_stock` (the `--stock-minimap2` flag) forces plain `minimap2`, skipping
/// the mm2-fast preference, so callers can opt back into the reference mapper.
/// An explicit `--minimap2`/`INSPECTOR_MINIMAP2` override always wins regardless.
pub fn resolve_minimap2(cli_override: Option<&str>, use_stock: bool) -> String {
    if let Some(p) = cli_override
        && !p.trim().is_empty()
    {
        return p.to_string();
    }
    if let Ok(p) = std::env::var("INSPECTOR_MINIMAP2")
        && !p.trim().is_empty()
    {
        return p;
    }
    if !use_stock {
        for name in ["mm2-fast", "minimap2.avx512bw"] {
            if let Some(found) = find_executable(name) {
                return found;
            }
        }
    }
    "minimap2".to_string()
}

/// Find an executable on `PATH` or as an explicit filesystem path.
pub fn find_executable(bin: &str) -> Option<String> {
    let p = Path::new(bin);
    if p.components().count() > 1 {
        return p.is_file().then(|| bin.to_string());
    }
    let path_var = std::env::var_os("PATH")?;
    for dir in std::env::split_paths(&path_var) {
        let candidate = dir.join(bin);
        if candidate.is_file() {
            return Some(candidate.to_string_lossy().into_owned());
        }
    }
    None
}

/// Verify an external binary can be invoked (e.g. `minimap2 --version`).
pub fn check_tool(bin: &str, version_arg: &str, env_hint: &str, purpose: &str) -> io::Result<()> {
    let status = Command::new(bin)
        .arg(version_arg)
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status();

    match status {
        Ok(s) if s.success() => Ok(()),
        Ok(s) => Err(io::Error::other(format!(
            "External tool '{bin}' (needed for {purpose}) exited with status {s} when running `{bin} {version_arg}`."
        ))),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!(
                "Required tool '{bin}' not found on PATH (needed for {purpose}). \
                 Install it (e.g. via conda/mamba/apt) or specify its path via {env_hint}."
            ),
        )),
        Err(e) => Err(io::Error::other(format!(
            "Failed to run '{bin}' (needed for {purpose}): {e}"
        ))),
    }
}

/// Single-quote a string for safe inclusion inside `sh -c "..."`.
pub fn shell_quote(s: &str) -> String {
    format!("'{}'", s.replace('\'', "'\\''"))
}

/// Run a shell pipeline via `/bin/sh -c` and return an error on non-zero exit.
pub fn run_shell(cmd: &str) -> io::Result<()> {
    let status = Command::new("sh").arg("-c").arg(cmd).status()?;
    if !status.success() {
        return Err(io::Error::other(format!("command failed: {cmd}")));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolve_prefers_cli_over_env_and_default() {
        assert_eq!(
            resolve_tool(Some("/custom/mm2"), "NONEXISTENT_ENV_VAR_XYZ", "minimap2"),
            "/custom/mm2"
        );
        assert_eq!(
            resolve_tool(None, "NONEXISTENT_ENV_VAR_XYZ", "minimap2"),
            "minimap2"
        );
    }

    #[test]
    fn minimap2_cli_override_always_wins() {
        // Explicit --minimap2 wins over both the mm2-fast preference and stock.
        assert_eq!(resolve_minimap2(Some("/custom/mm2"), false), "/custom/mm2");
        assert_eq!(resolve_minimap2(Some("/custom/mm2"), true), "/custom/mm2");
        // Blank override is ignored (falls through to resolution).
        // use_stock with no override/env resolves to plain minimap2.
        if std::env::var("INSPECTOR_MINIMAP2").is_err() {
            assert_eq!(resolve_minimap2(None, true), "minimap2");
        }
    }

    #[test]
    fn missing_tool_gives_helpful_error() {
        let err = check_tool(
            "definitely_missing_bio_tool_xyz",
            "--version",
            "INSPECTOR_X",
            "testing",
        )
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::NotFound);
        assert!(err.to_string().contains("INSPECTOR_X"));
    }
}
