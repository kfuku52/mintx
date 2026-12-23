//! Optional in-memory schema parser selection via NCBI kfg/config.h.
use std::{
    env,
    ffi::{c_char, c_void, CStr},
    ptr,
};

use anyhow::Result;
use libloading::Library;

use super::{check, Api, Handle, Rc, Release};

// Older libraries may not expose all configuration functions.
pub(super) struct ConfigApi {
    make: unsafe extern "C" fn(*mut *mut c_void, Handle) -> Rc,
    read: unsafe extern "C" fn(Handle, *const c_char, *mut u64) -> Rc,
    write: unsafe extern "C" fn(*mut c_void, *const c_char, *const c_char) -> Rc,
    release: Release,
}

impl ConfigApi {
    pub(super) fn load(lib: &Library) -> Option<Self> {
        // SAFETY: signatures match kfg/config.h. The parent Api owns lib
        // for the lifetime of the function pointers.
        unsafe {
            Some(Self {
                make: *lib.get("KConfigMake").ok()?,
                read: *lib.get("KConfigReadU64").ok()?,
                write: *lib.get("KConfigWriteString").ok()?,
                release: *lib.get("KConfigRelease").ok()?,
            })
        }
    }
}

// KConfig is process-wide. Hold LIFECYCLE for the entire override and
// never commit it to disk. Parser 1 streams the embedded schema, avoiding
// the large parse tree built by parser 2 even for very small archives.
pub(super) struct SchemaParser {
    api: &'static ConfigApi,
    config: *mut c_void,
    changed: bool,
}

impl SchemaParser {
    const KEY: &'static CStr = c"vdb/schema/version";

    pub(super) fn streaming(api: &'static Api) -> Option<Self> {
        if env::var_os("VDB_SCHEMA").is_some() {
            return None;
        }
        let api = api.config.as_ref()?;
        let mut config = ptr::null_mut();
        // SAFETY: KConfigMake writes one owned reference on success.
        if unsafe { (api.make)(&mut config, ptr::null()) } != 0 {
            return None;
        }
        let mut guard = Self {
            api,
            config,
            changed: false,
        };
        let mut version = 0;
        // SAFETY: config is live, the key is NUL-terminated and version writable.
        let rc = unsafe { (api.read)(config, Self::KEY.as_ptr(), &mut version) };
        if rc != 0 || version != 2 || guard.set(c"1") != 0 {
            return None;
        }
        guard.changed = true;
        Some(guard)
    }

    fn set(&self, value: &CStr) -> Rc {
        // SAFETY: the guard owns a live config reference and both strings
        // remain valid for the call.
        unsafe { (self.api.write)(self.config, Self::KEY.as_ptr(), value.as_ptr()) }
    }

    pub(super) fn restore(&mut self) -> Result<()> {
        check(self.set(c"2"), "restore schema parser")?;
        self.changed = false;
        Ok(())
    }
}

impl Drop for SchemaParser {
    fn drop(&mut self) {
        if self.changed {
            self.set(c"2");
        }
        // SAFETY: release the one reference acquired in streaming().
        unsafe {
            (self.api.release)(self.config);
        }
    }
}
