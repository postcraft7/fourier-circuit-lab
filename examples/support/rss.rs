#[cfg(target_os = "macos")]
pub fn peak() -> usize {
    mac_rss() as usize
}
#[cfg(target_os = "macos")]
// The macOS SDK defines struct rusage as two timevals followed by fourteen longs.
fn mac_rss() -> i64 {
    use std::ffi::c_long;
    #[repr(C)]
    struct Timeval {
        sec: c_long,
        usec: i32,
    }
    #[repr(C)]
    struct Usage {
        user: Timeval,
        system: Timeval,
        counters: [c_long; 14],
    }
    unsafe extern "C" {
        fn getrusage(who: i32, usage: *mut Usage) -> i32;
    }
    let mut u = std::mem::MaybeUninit::<Usage>::uninit();
    assert_eq!(unsafe { getrusage(0, u.as_mut_ptr()) }, 0);
    unsafe { u.assume_init() }.counters[0]
}

#[cfg(windows)]
#[path = "../image_hybrid/windows.rs"]
mod windows;
#[cfg(windows)]
pub fn peak() -> usize {
    windows::peak_working_set()
}
#[cfg(not(any(windows, target_os = "macos")))]
pub fn peak() -> usize {
    0
}
