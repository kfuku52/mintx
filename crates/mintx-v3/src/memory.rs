//! Cooperative RSS budget. Use live residency for decisions and the
//! process high-water mark only for reporting.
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
    /// The configured RSS budget in bytes, or None for an unlimited run.
    pub fn bytes(self) -> Option<u64> {
        self.0
    }

    pub(crate) fn available(self) -> Result<u64> {
        if let Some(limit) = self.0 {
            Ok(limit.saturating_sub(current_rss()?))
        } else {
            Ok(u64::MAX)
        }
    }

    /// Leave room for concurrent workers and the next input batch.
    pub(crate) fn pressure(self, additional: u64) -> Result<bool> {
        let Some(limit) = self.0 else {
            return Ok(false);
        };
        let margin = (limit / 8).min(128 << 20);
        Ok(self.available()? < margin.saturating_add(additional))
    }

    pub(crate) fn plan(self, threads: usize) -> Result<(usize, usize)> {
        const BATCH: usize = 1024;
        if self.0.is_none() {
            return Ok((threads, BATCH));
        }
        let free = self.available()?;
        let workers = threads.min((free / (8 << 20)).max(1) as usize);
        let batch = (free / workers as u64 / 16384).clamp(32, BATCH as u64);
        Ok((workers, batch as usize))
    }

    /// Check current process residency at a cooperative stage boundary.
    pub fn check(self, stage: &str) -> Result<()> {
        if let Some(limit) = self.0 {
            let mut rss = current_rss()?;
            if rss > limit {
                release_unused();
                rss = current_rss()?;
            }
            ensure!(
                rss <= limit,
                "--max-memory budget exhausted during {stage} (current RSS {rss} bytes, limit {limit}). Increase --max-memory or reduce --threads"
            );
        }
        Ok(())
    }
}

#[cfg(target_os = "linux")]
fn current_rss() -> Result<u64> {
    let stat = std::fs::read_to_string("/proc/self/statm")?;
    let pages: u64 = stat
        .split_whitespace()
        .nth(1)
        .ok_or_else(|| anyhow::anyhow!("missing resident page count"))?
        .parse()?;
    // SAFETY: sysconf takes no pointers and has no preconditions.
    let size = unsafe { libc::sysconf(libc::_SC_PAGESIZE) };
    ensure!(size > 0, "cannot determine resident page size");
    Ok(pages * size as u64)
}

// The native allocator can retain freed batches after a spill.
pub(crate) fn release_unused() {
    #[cfg(target_os = "macos")]
    unsafe {
        unsafe extern "C" {
            fn malloc_zone_pressure_relief(zone: *mut libc::c_void, goal: usize) -> usize;
        }
        // SAFETY: null selects all zones and zero requests all unused pages.
        malloc_zone_pressure_relief(std::ptr::null_mut(), 0);
    }
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    // SAFETY: return unused allocator pages, with no retained padding.
    unsafe {
        libc::malloc_trim(0);
    }
}

#[cfg(target_os = "macos")]
#[allow(deprecated)] // libc still exposes the system mach_task_self port.
fn current_rss() -> Result<u64> {
    let mut info = std::mem::MaybeUninit::<libc::mach_task_basic_info>::uninit();
    let mut count = libc::MACH_TASK_BASIC_INFO_COUNT;
    // SAFETY: the flavor, output structure and word count correspond.
    let status = unsafe {
        libc::task_info(
            libc::mach_task_self(),
            libc::MACH_TASK_BASIC_INFO,
            info.as_mut_ptr().cast(),
            &mut count,
        )
    };
    ensure!(
        status == libc::KERN_SUCCESS && count == libc::MACH_TASK_BASIC_INFO_COUNT,
        "cannot measure current RSS (task_info status {status})"
    );
    // SAFETY: task_info initialized the complete structure.
    Ok(unsafe { info.assume_init() }.resident_size)
}

#[cfg(not(any(target_os = "linux", target_os = "macos")))]
fn current_rss() -> Result<u64> {
    peak_rss()
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
pub fn peak_rss() -> Result<u64> {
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
pub fn peak_rss() -> Result<u64> {
    anyhow::bail!("--max-memory requires Linux or macOS")
}

#[cfg(test)]
pub(crate) const HAS_RSS: bool = cfg!(any(target_os = "linux", target_os = "macos"));

// Budgeted calls must report unavailable RSS on unsupported platforms.
// Keep exercising their unbounded counterparts in the same tests.
#[cfg(test)]
pub(crate) fn check_budget_result<T>(memory: MemoryLimit, result: Result<T>) -> Result<Option<T>> {
    if HAS_RSS || memory.bytes().is_none() {
        return result.map(Some);
    }
    let error = result.err().expect("budget requires live RSS");
    assert_eq!(error.to_string(), "--max-memory requires Linux or macOS");
    Ok(None)
}

#[cfg(test)]
pub(crate) fn test_budget(value: &str) -> MemoryLimit {
    if HAS_RSS {
        value.parse().unwrap()
    } else {
        MemoryLimit::default()
    }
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
