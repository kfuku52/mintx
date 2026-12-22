//! Cooperative, process-wide RSS budget. The OS high-water mark also catches
//! short peaks between checkpoints, including allocations in worker threads.
use anyhow::{ensure, Result};

#[derive(Clone, Copy, Debug, Default)]
pub struct MemoryLimit(Option<u64>);

impl std::str::FromStr for MemoryLimit {
    type Err = &'static str;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        let end = value.bytes().take_while(u8::is_ascii_digit).count();
        let n = value[..end]
            .parse::<u64>()
            .map_err(|_| "expected a positive size, e.g. 8G")?;
        let scale = match value[end..].to_ascii_lowercase().as_str() {
            "" | "b" => 1,
            "k" | "kb" | "kib" => 1 << 10,
            "m" | "mb" | "mib" => 1 << 20,
            "g" | "gb" | "gib" => 1 << 30,
            "t" | "tb" | "tib" => 1 << 40,
            _ => return Err("expected bytes or a binary K, M, G or T suffix"),
        };
        let bytes = n
            .checked_mul(scale)
            .filter(|x| *x > 0)
            .ok_or("memory size is zero or too large")?;
        Ok(Self(Some(bytes)))
    }
}

impl MemoryLimit {
    pub(crate) fn bytes(self) -> Option<u64> {
        self.0
    }

    pub(crate) fn check(self, stage: &str) -> Result<()> {
        self.reserve(stage, 0)
    }

    pub(crate) fn reserve(self, stage: &str, additional: u64) -> Result<()> {
        if let Some(limit) = self.0 {
            let peak = peak_rss()?;
            // Allow room for one more batch and for concurrent workers.
            let margin = (limit / 8).min(128 << 20);
            ensure!(
                peak.saturating_add(additional) <= limit - margin,
                "--max-memory budget exhausted during {stage} (peak RSS {peak} bytes, additional {additional}, reserve {margin}, limit {limit}). Increase --max-memory or reduce --threads"
            );
        }
        Ok(())
    }
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
pub(crate) fn peak_rss() -> Result<u64> {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // SAFETY: getrusage initializes the supplied rusage on success only.
    let status = unsafe { libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) };
    if status != 0 {
        return Err(std::io::Error::last_os_error().into());
    }
    // SAFETY: the successful call above initialized the output.
    let rss = unsafe { usage.assume_init() }.ru_maxrss;
    let scale = if cfg!(target_os = "macos") { 1 } else { 1024 };
    Ok(u64::try_from(rss)? * scale)
}

#[cfg(not(any(target_os = "linux", target_os = "macos")))]
pub(crate) fn peak_rss() -> Result<u64> {
    anyhow::bail!("--max-memory requires Linux or macOS")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_are_positive_checked_binary_quantities() {
        for (s, expected) in [
            ("8G", 8 << 30),
            ("32MiB", 32 << 20),
            ("12kb", 12 << 10),
            ("1t", 1 << 40),
            ("1", 1),
        ] {
            assert_eq!(s.parse::<MemoryLimit>().unwrap().bytes(), Some(expected));
        }
        for s in [
            "",
            "10X",
            "M",
            "0",
            "-1G",
            "1.1G",
            "9 G",
            "9🦀",
            "18446744073709551615k",
        ] {
            assert!(s.parse::<MemoryLimit>().is_err(), "{s}");
        }
    }
}
