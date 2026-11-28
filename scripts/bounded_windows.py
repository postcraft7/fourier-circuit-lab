"""Run one Windows benchmark worker with a wall deadline and working-set guard."""
import argparse
import ctypes
from ctypes import wintypes
import subprocess
import sys
import time

LIMIT_KIB = 900 * 1024


class MemoryCounters(ctypes.Structure):
    _fields_ = [("cb", wintypes.DWORD), ("page_fault_count", wintypes.DWORD)] + [
        (name, ctypes.c_size_t) for name in (
            "peak_working_set", "working_set", "peak_paged_pool", "paged_pool",
            "peak_nonpaged_pool", "nonpaged_pool", "pagefile", "peak_pagefile",
        )
    ]


def memory_query():
    query = ctypes.WinDLL("psapi", use_last_error=True).GetProcessMemoryInfo
    query.argtypes = (wintypes.HANDLE, ctypes.POINTER(MemoryCounters), wintypes.DWORD)
    query.restype = wintypes.BOOL
    return query


def peak_working_set_bytes():
    process = ctypes.WinDLL("kernel32").GetCurrentProcess
    process.argtypes = ()
    process.restype = wintypes.HANDLE
    info = MemoryCounters()
    info.cb = ctypes.sizeof(info)
    if not memory_query()(process(), ctypes.byref(info), info.cb):
        raise ctypes.WinError(ctypes.get_last_error())
    return info.peak_working_set


def measure(command, seconds):
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    query = memory_query()
    kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
    kernel.OpenProcess.restype = wintypes.HANDLE
    kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
    kernel.CloseHandle.restype = wintypes.BOOL
    info = MemoryCounters()
    info.cb = ctypes.sizeof(info)
    peak = 0
    with subprocess.Popen(command) as process:
        deadline = time.monotonic() + seconds
        handle = None
        try:
            handle = kernel.OpenProcess(0x1000, False, process.pid)  # PROCESS_QUERY_LIMITED_INFORMATION
            if not handle and process.poll() is None:
                raise ctypes.WinError(ctypes.get_last_error())
            while handle:
                if not query(handle, ctypes.byref(info), info.cb):
                    if process.poll() is not None:
                        break
                    raise ctypes.WinError(ctypes.get_last_error())
                peak = max(peak, info.working_set // 1024)
                if peak >= LIMIT_KIB:
                    raise MemoryError(f"working set reached {peak} KiB")
                if process.poll() is not None:
                    break
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise TimeoutError(f"{seconds}s wall deadline")
                try:
                    process.wait(timeout=min(0.1, remaining))
                except subprocess.TimeoutExpired:
                    pass
        finally:
            if process.poll() is None:
                process.kill()
                process.wait()
            if handle:
                kernel.CloseHandle(handle)
            print(f"sampled_peak_kib={peak} exit={process.returncode}", file=sys.stderr)
        return process.returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seconds", type=int, required=True)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.seconds < 1 or len(args.command) < 2 or args.command[0] != "--":
        parser.error("use --seconds S -- COMMAND ...")
    return measure(args.command[1:], args.seconds)


if __name__ == "__main__":
    raise SystemExit(main())
