//! Peak resident working set for the current native Windows worker.
use std::ffi::c_void;
use std::mem::MaybeUninit;

#[repr(C)]
struct Counters {
    size: u32,
    faults: u32,
    peak_working_set: usize,
    other_counters: [usize; 7],
}

#[link(name = "kernel32")]
unsafe extern "system" {
    fn GetCurrentProcess() -> *mut c_void;
    fn K32GetProcessMemoryInfo(process: *mut c_void, counters: *mut Counters, size: u32) -> i32;
}

pub(super) fn peak_working_set() -> usize {
    let mut counters = MaybeUninit::<Counters>::uninit();
    let size = size_of::<Counters>() as u32;
    let ok = unsafe { K32GetProcessMemoryInfo(GetCurrentProcess(), counters.as_mut_ptr(), size) };
    assert_ne!(
        ok,
        0,
        "GetProcessMemoryInfo: {}",
        std::io::Error::last_os_error()
    );
    unsafe { counters.assume_init() }.peak_working_set
}
