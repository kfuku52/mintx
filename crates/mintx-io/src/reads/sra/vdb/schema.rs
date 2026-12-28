//! In-memory VDB settings via NCBI kfg/config.h. Never commit to disk.
use std::{
    env,
    ffi::{c_char, c_void, CStr},
    ptr,
};

use anyhow::{ensure, Context, Result};
use libloading::Library;

use super::{check, Api, Handle, Rc, Release};

// Older libraries may not expose all configuration functions.
pub(super) struct ConfigApi {
    make: unsafe extern "C" fn(*mut *mut c_void, Handle) -> Rc,
    read_version: Option<unsafe extern "C" fn(Handle, *const c_char, *mut u64) -> Rc>,
    read_bool: Option<unsafe extern "C" fn(Handle, *const c_char, *mut bool) -> Rc>,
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
                read_version: lib.get("KConfigReadU64").ok().map(|f| *f),
                read_bool: lib.get("KConfigReadBool").ok().map(|f| *f),
                write: *lib.get("KConfigWriteString").ok()?,
                release: *lib.get("KConfigRelease").ok()?,
            })
        }
    }
}

pub(super) struct Config {
    api: &'static ConfigApi,
    ptr: *mut c_void,
}

impl Config {
    fn open(api: &'static Api) -> Result<Self> {
        let api = api
            .config
            .as_ref()
            .context("missing VDB configuration API")?;
        let mut raw = ptr::null_mut();
        // SAFETY: KConfigMake writes one owned reference on success.
        check(
            unsafe { (api.make)(&mut raw, ptr::null()) },
            "open configuration",
        )?;
        Ok(Self { api, ptr: raw })
    }

    fn set(&self, key: &CStr, value: &CStr) -> Rc {
        // SAFETY: the config is live and both strings remain valid for the call.
        unsafe { (self.api.write)(self.ptr, key.as_ptr(), value.as_ptr()) }
    }

    pub(super) fn offline(api: &'static Api) -> Result<Self> {
        let config = Self::open(api)?;
        let read = config.api.read_bool.context("missing KConfigReadBool")?;
        let key = c"/repository/remote/disabled";
        check(config.set(key, c"true"), "disable remote repositories")?;
        let mut disabled = false;
        // SAFETY: the key is NUL-terminated and the output is writable.
        check(
            unsafe { read(config.ptr, key.as_ptr(), &mut disabled) },
            "verify remote access policy",
        )?;
        ensure!(disabled, "VDB remote access is still enabled");
        Ok(config)
    }
}

impl Drop for Config {
    fn drop(&mut self) {
        // SAFETY: release the one reference acquired in open().
        unsafe { (self.api.release)(self.ptr) };
    }
}

// Hold LIFECYCLE for the entire parser override. Parser 1 streams the
// embedded schema, avoiding the large parse tree built by parser 2.
pub(super) struct SchemaParser {
    config: Config,
    changed: bool,
}

impl SchemaParser {
    const KEY: &'static CStr = c"vdb/schema/version";

    pub(super) fn streaming(api: &'static Api) -> Option<Self> {
        if env::var_os("VDB_SCHEMA").is_some() {
            return None;
        }
        let read = api.config.as_ref()?.read_version?;
        let config = Config::open(api).ok()?;
        let mut version = 0;
        // SAFETY: config is live, the key is NUL-terminated and version writable.
        let rc = unsafe { read(config.ptr, Self::KEY.as_ptr(), &mut version) };
        if rc != 0 || version != 2 || config.set(Self::KEY, c"1") != 0 {
            return None;
        }
        Some(Self {
            config,
            changed: true,
        })
    }

    pub(super) fn restore(&mut self) -> Result<()> {
        check(self.config.set(Self::KEY, c"2"), "restore schema parser")?;
        self.changed = false;
        Ok(())
    }
}

impl Drop for SchemaParser {
    fn drop(&mut self) {
        if self.changed {
            self.config.set(Self::KEY, c"2");
        }
    }
}
