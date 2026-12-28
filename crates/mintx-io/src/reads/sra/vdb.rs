//! The read-only subset of the NCBI VDB C API, loaded only for SRA inputs.
//! Signatures follow interfaces/vdb/{manager,database,table,cursor,blob}.h.
mod schema;

use schema::{ConfigApi, SchemaParser};
use std::{
    env,
    ffi::{c_char, c_void, CStr, CString},
    path::{Path, PathBuf},
    ptr, slice,
    sync::{Mutex, OnceLock},
};

use anyhow::{bail, ensure, Context, Result};
use libloading::Library;

type Handle = *const c_void;
type Rc = u32;
type Release = unsafe extern "C" fn(Handle) -> Rc;
type Open = unsafe extern "C" fn(Handle, *mut Handle, Handle, *const c_char, ...) -> Rc;
type Cell = unsafe extern "C" fn(Handle, i64, *mut u32, *mut Handle, *mut u32, *mut u32) -> Rc;

struct Api {
    config: Option<ConfigApi>,
    make: unsafe extern "C" fn(*mut Handle, Handle) -> Rc,
    open_db: Open,
    open_table: Open,
    db_table: unsafe extern "C" fn(Handle, *mut Handle, *const c_char, ...) -> Rc,
    cursor: unsafe extern "C" fn(Handle, *mut Handle, usize) -> Rc,
    add_column: unsafe extern "C" fn(Handle, *mut u32, *const c_char, ...) -> Rc,
    open_cursor: unsafe extern "C" fn(Handle) -> Rc,
    range: unsafe extern "C" fn(Handle, u32, *mut i64, *mut u64) -> Rc,
    get_blob: unsafe extern "C" fn(Handle, *mut Handle, i64, u32) -> Rc,
    blob_range: unsafe extern "C" fn(Handle, *mut i64, *mut u64) -> Rc,
    release_blob: Release,
    cell: Cell,
    release_cursor: Release,
    release_table: Release,
    release_db: Release,
    release_manager: Release,
    _library: Library,
}

#[cfg(target_os = "macos")]
const LIBRARIES: &[&str] = &["libncbi-vdb.3.dylib", "libncbi-vdb.dylib"];
#[cfg(windows)]
const LIBRARIES: &[&str] = &["ncbi-vdb.dll"];
#[cfg(not(any(target_os = "macos", windows)))]
const LIBRARIES: &[&str] = &["libncbi-vdb.so.3", "libncbi-vdb.so"];

fn library() -> Result<Library> {
    let candidates = if let Some(path) = env::var_os("MINTX_VDB_LIBRARY") {
        vec![PathBuf::from(path)]
    } else {
        let mut paths = Vec::new();
        if let Some(prefix) = env::var_os("CONDA_PREFIX")
            .map(PathBuf::from)
            .filter(|p| p.is_absolute())
        {
            paths.extend(LIBRARIES.iter().map(|s| prefix.join("lib").join(s)));
        }
        paths.extend(LIBRARIES.iter().map(PathBuf::from));
        paths
    };
    let mut errors = Vec::new();
    for path in candidates {
        // SAFETY: use the user's library override or installed NCBI library.
        // Never derive a library path from the archive or its parent directory.
        match unsafe { Library::new(&path) } {
            Ok(lib) => return Ok(lib),
            Err(e) => errors.push(format!("{}: {e}", path.display())),
        }
    }
    bail!("SRA input requires libncbi-vdb. Install ncbi-vdb or set MINTX_VDB_LIBRARY to the shared library path ({})", errors.join(", "))
}

impl Api {
    fn load() -> Result<Self> {
        let lib = library()?;
        // SAFETY: function pointer types match the NCBI headers. Keep the
        // library resident for the lifetime of all symbols and native handles.
        unsafe {
            Ok(Self {
                config: ConfigApi::load(&lib),
                make: *lib.get("VDBManagerMakeRead")?,
                open_db: *lib.get("VDBManagerOpenDBRead")?,
                open_table: *lib.get("VDBManagerOpenTableRead")?,
                db_table: *lib.get("VDatabaseOpenTableRead")?,
                cursor: *lib.get("VTableCreateCachedCursorRead")?,
                add_column: *lib.get("VCursorAddColumn")?,
                open_cursor: *lib.get("VCursorOpen")?,
                range: *lib.get("VCursorIdRange")?,
                get_blob: *lib.get("VCursorGetBlobDirect")?,
                blob_range: *lib.get("VBlobIdRange")?,
                release_blob: *lib.get("VBlobRelease")?,
                cell: *lib.get("VBlobCellData")?,
                release_cursor: *lib.get("VCursorRelease")?,
                release_table: *lib.get("VTableRelease")?,
                release_db: *lib.get("VDatabaseRelease")?,
                release_manager: *lib.get("VDBManagerRelease")?,
                _library: lib,
            })
        }
    }
}

// Manager construction and destruction touch process-wide VDB configuration.
// Each cursor stays on its opening thread and owns all of its parent handles.
static LIFECYCLE: Mutex<()> = Mutex::new(());
static API: OnceLock<Api> = OnceLock::new();

fn api() -> Result<&'static Api> {
    if let Some(api) = API.get() {
        return Ok(api);
    }
    let library = Api::load()?;
    Ok(API.get_or_init(|| library))
}

pub(in crate::reads) fn check_library() -> Result<()> {
    api().map(|_| ())
}

/// Disable remote repositories in the process-wide in-memory KConfig.
/// Call before the first manager in a dedicated offline process. Keep the
/// reference through all passes, including lazy reference decoding. No commit.
pub fn offline_vdb() -> Result<impl Drop> {
    let _guard = LIFECYCLE.lock().unwrap_or_else(|e| e.into_inner());
    schema::Config::offline(api()?)
}

/// Locate the image that supplies the manager used by every SRA cursor.
/// Query the loaded symbol so this also covers loader search paths and
/// overrides of absolute names by the platform loader.
#[cfg(unix)]
pub fn vdb_library_path() -> Result<PathBuf> {
    use std::{ffi::OsStr, mem::MaybeUninit, os::unix::ffi::OsStrExt};

    let make = api()?.make;
    let mut info = MaybeUninit::<libc::Dl_info>::uninit();
    // SAFETY: the static Api keeps the function and its image loaded.
    // dladdr fills info on success and owns the NUL-terminated filename.
    unsafe {
        ensure!(
            libc::dladdr(make as *const c_void, info.as_mut_ptr()) != 0,
            "cannot locate loaded VDB library"
        );
        let name = info.assume_init().dli_fname;
        ensure!(!name.is_null(), "missing loaded VDB library name");
        Ok(PathBuf::from(OsStr::from_bytes(
            CStr::from_ptr(name).to_bytes(),
        )))
    }
}

pub(super) struct Cursor {
    api: &'static Api,
    manager: Handle,
    database: Handle,
    table: Handle,
    cursor: Handle,
}

fn check(rc: Rc, operation: &str) -> Result<()> {
    ensure!(rc == 0, "VDB {operation} failed (rc=0x{rc:08x})");
    Ok(())
}

impl Cursor {
    pub fn open<T>(path: &Path, bind: impl Fn(&mut Self) -> Result<T>) -> Result<(Self, T)> {
        // Absolute paths keep accession resolution in MinTx, even for bare filenames.
        let path = path.canonicalize()?;
        let path = CString::new(path.as_os_str().as_encoded_bytes())?;
        ensure!(
            !path.as_bytes().contains(&b'%'),
            "VDB does not support '%' in paths"
        );
        let api = api()?;
        let mut prefer_streaming = true;
        loop {
            let mut cursor = Self {
                api,
                manager: ptr::null(),
                database: ptr::null(),
                table: ptr::null(),
                cursor: ptr::null(),
            };
            // The lock must drop before any partially initialized cursor.
            let _guard = LIFECYCLE.lock().unwrap_or_else(|e| e.into_inner());
            let parser = if prefer_streaming {
                SchemaParser::streaming(api)
            } else {
                None
            };
            let result = cursor.initialize(&path).and_then(|()| bind(&mut cursor));
            if let Some(mut parser) = parser {
                parser.restore()?;
                if result.is_err() {
                    // A newer schema may need parser 2. Retry from a fresh
                    // manager only during setup, before emitting any rows.
                    prefer_streaming = false;
                    continue;
                }
            }
            let bound = result?;
            return Ok((cursor, bound));
        }
    }

    fn initialize(&mut self, path: &CStr) -> Result<()> {
        let api = self.api;
        // SAFETY: each call writes an owned handle, used only after success.
        // VDB paths are printf-style arguments, never use the path as the format.
        unsafe {
            check((api.make)(&mut self.manager, ptr::null()), "create manager")?;
            let flat = (api.open_table)(
                self.manager,
                &mut self.table,
                ptr::null(),
                c"%s".as_ptr(),
                path.as_ptr(),
            );
            if flat != 0 {
                check(
                    (api.open_db)(
                        self.manager,
                        &mut self.database,
                        ptr::null(),
                        c"%s".as_ptr(),
                        path.as_ptr(),
                    ),
                    "open SRA table or database",
                )?;
                check(
                    (api.db_table)(self.database, &mut self.table, c"SEQUENCE".as_ptr()),
                    "open SEQUENCE",
                )?;
            }
            // Each column below holds its current blob for forward iteration.
            // Avoid retaining old blobs in a second cursor-wide LRU.
            check(
                (api.cursor)(self.table, &mut self.cursor, 0),
                "create cursor",
            )?;
        }
        Ok(())
    }

    pub fn column(&mut self, name: &CStr) -> Result<Column> {
        let mut idx = 0;
        // SAFETY: the cursor is live and the column specification is NUL-terminated.
        let rc =
            unsafe { (self.api.add_column)(self.cursor, &mut idx, c"%s".as_ptr(), name.as_ptr()) };
        check(rc, "add column").with_context(|| format!("column {}", name.to_string_lossy()))?;
        Ok(Column {
            api: self.api,
            idx,
            blob: ptr::null(),
            first: 0,
            count: 0,
        })
    }

    pub fn rows(&mut self, col: &Column) -> Result<std::ops::Range<i64>> {
        let (mut first, mut count) = (0, 0);
        // SAFETY: the column was added to this cursor and both outputs are writable.
        unsafe {
            check((self.api.open_cursor)(self.cursor), "open cursor")?;
            check(
                (self.api.range)(self.cursor, col.idx, &mut first, &mut count),
                "read spot range",
            )?;
        }
        let end = first
            .checked_add_unsigned(count)
            .context("invalid SRA spot range")?;
        Ok(first..end)
    }
}

// Each column has independent block boundaries. Keep one reference per
// column to serve consecutive rows without a cursor lookup for each cell.
pub(super) struct Column {
    api: &'static Api,
    idx: u32,
    blob: Handle,
    first: i64,
    count: u64,
}

impl Column {
    #[cold]
    fn load(&mut self, cursor: &mut Cursor, row: i64) -> Result<()> {
        self.count = 0;
        // SAFETY: the cursor is open. GetBlobDirect returns an owned reference.
        // Release the previous block before decoding its replacement.
        unsafe {
            (self.api.release_blob)(self.blob);
            self.blob = ptr::null();
            check(
                (self.api.get_blob)(cursor.cursor, &mut self.blob, row, self.idx),
                "get blob",
            )?;
            check(
                (self.api.blob_range)(self.blob, &mut self.first, &mut self.count),
                "read blob range",
            )?;
        }
        ensure!(self.contains(row), "invalid VDB blob range");
        Ok(())
    }

    fn contains(&self, row: i64) -> bool {
        row >= self.first && row.abs_diff(self.first) < self.count
    }

    // The cell belongs to this column's current blob. Borrowing it prevents
    // replacement until the caller has finished using the bytes.
    pub fn cell(&mut self, cursor: &mut Cursor, row: i64, width: u32) -> Result<&[u8]> {
        if !self.contains(row) {
            self.load(cursor, row)
                .with_context(|| format!("column index {}", self.idx))?;
        }
        let (mut bits, mut base, mut offset, mut len) = (0, ptr::null(), 0, 0);
        // SAFETY: VDB borrows the live blob and fills these four out parameters.
        let rc =
            unsafe { (self.api.cell)(self.blob, row, &mut bits, &mut base, &mut offset, &mut len) };
        check(rc, "read cell").with_context(|| format!("column index {}", self.idx))?;
        ensure!(
            bits == width && offset == 0,
            "unexpected VDB cell layout ({bits} bits, offset {offset})"
        );
        if len == 0 {
            return Ok(&[]);
        }
        let bytes = (len as usize)
            .checked_mul((bits / 8) as usize)
            .context("oversized VDB cell")?;
        ensure!(
            !base.is_null() && bytes <= isize::MAX as usize,
            "invalid VDB cell"
        );
        // SAFETY: the successful call yielded len byte-aligned elements of
        // the checked width, owned by the exclusively borrowed blob.
        Ok(unsafe { slice::from_raw_parts(base.cast(), bytes) })
    }
}

impl Drop for Column {
    fn drop(&mut self) {
        // SAFETY: release the owned reference. VBlobRelease accepts NULL.
        unsafe {
            (self.api.release_blob)(self.blob);
        }
    }
}

impl Drop for Cursor {
    fn drop(&mut self) {
        let _guard = LIFECYCLE.lock().unwrap_or_else(|e| e.into_inner());
        for (handle, release) in [
            (self.cursor, self.api.release_cursor),
            (self.table, self.api.release_table),
            (self.database, self.api.release_db),
            (self.manager, self.api.release_manager),
        ] {
            if !handle.is_null() {
                // SAFETY: release each owned reference once, children first.
                unsafe {
                    release(handle);
                }
            }
        }
    }
}
