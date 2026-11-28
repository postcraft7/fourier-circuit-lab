"""Windows worker for the centered float32 convolution contract."""
import argparse
from contextlib import ExitStack
import ctypes
import json
from pathlib import Path
from time import perf_counter_ns

import cv2
import numpy as np

from bounded_windows import peak_working_set_bytes

METHODS = ("spatial", "filter2d", "opencv_dft")


def load_spatial():
    dll = ctypes.CDLL(str(Path("target/image-spatial.dll").resolve()))
    array = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
    integer, handle = ctypes.c_int, ctypes.c_void_p
    dll.spatial_fixture.argtypes = (integer, integer, array, array)
    dll.spatial_fixture.restype = integer
    dll.spatial_create.argtypes = (integer, integer, array)
    dll.spatial_create.restype = handle
    dll.spatial_apply.argtypes = (handle, array, array)
    dll.spatial_apply.restype = None
    dll.spatial_storage.argtypes = (handle,)
    dll.spatial_storage.restype = ctypes.c_size_t
    dll.spatial_destroy.argtypes = (handle,)
    dll.spatial_destroy.restype = None
    return dll


def prepare(method, spatial, image, kernel, out, resources):
    n, k = len(image), len(kernel)
    if method == "spatial":
        plan = spatial.spatial_create(n, k, kernel)
        if not plan:
            raise MemoryError("spatial plan allocation failed")
        resources.callback(spatial.spatial_destroy, plan)
        return lambda: spatial.spatial_apply(plan, image, out), spatial.spatial_storage(plan)
    if method == "filter2d":
        flipped = kernel[::-1, ::-1].copy()
        return (lambda: cv2.filter2D(image, -1, flipped, dst=out, borderType=cv2.BORDER_CONSTANT),
                flipped.nbytes)

    m = 1 << (n + k - 2).bit_length()
    data = np.zeros((m, m, 2), dtype=np.float32)
    spectrum = np.zeros_like(data)
    spectrum[:k, :k, 0] = kernel
    cv2.dft(spectrum, dst=spectrum)
    crop = slice(k // 2, k // 2 + n)

    def apply():
        data.fill(0)
        data[:n, :n, 0] = image
        cv2.dft(data, dst=data)
        cv2.mulSpectrums(data, spectrum, 0, c=data)
        cv2.idft(data, dst=data, flags=cv2.DFT_SCALE)
        out[:] = data[crop, crop, 0]

    return apply, data.nbytes + spectrum.nbytes


def verify(spatial, image, kernel, out, case):
    reference = np.empty_like(out)
    with ExitStack() as resources:
        apply, _ = prepare("spatial", spatial, image, kernel, reference, resources)
        apply()
    expected = reference.astype(np.float64)
    norm = np.linalg.norm(expected)
    peak = float(np.max(np.abs(expected)))
    for method in METHODS[1:]:
        with ExitStack() as resources:
            apply, _ = prepare(method, spatial, image, kernel, out, resources)
            apply()
        delta = out.astype(np.float64) - expected
        error = float(np.max(np.abs(delta)))
        rel = float(np.linalg.norm(delta) / norm) if norm else 0.0
        if (not np.isfinite(out).all() or error > 3e-5 * max(1, peak) or rel > 3e-5
                or (norm == 0 and error != 0)):
            raise ValueError(f"{method} failed the full-image reference check: {error=}, {rel=}")
        print(json.dumps(dict(method=method, case=case, pixels=out.size, max_abs=error,
                              relative_l2=rel, reference_max_abs=peak)))


def measure(method, spatial, image, kernel, out):
    with ExitStack() as resources:
        start = perf_counter_ns()
        apply, workspace = prepare(method, spatial, image, kernel, out, resources)
        ready = perf_counter_ns()
        apply()
        first = perf_counter_ns()
        samples = []
        for repeat in range(6):
            tick = perf_counter_ns()
            apply()
            elapsed = perf_counter_ns() - tick
            if repeat:
                samples.append(elapsed)
    print(json.dumps(dict(plan_ns=ready-start, first_total_ns=first-start, reuse_ns=samples,
                          explicit_bytes=workspace+image.nbytes+kernel.nbytes+out.nbytes,
                          process_max_rss_bytes=peak_working_set_bytes(),
                          checksum=float(out.sum(dtype=np.float64)))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=("check", *METHODS))
    parser.add_argument("side", type=int)
    parser.add_argument("kernel", type=int)
    args = parser.parse_args()
    n, k = args.side, args.kernel
    if not (8 <= n <= 1024 and 3 <= k <= min(63, n) and k % 2):
        parser.error("unsupported dimensions")
    cv2.setNumThreads(1)
    cv2.ocl.setUseOpenCL(False)
    spatial = load_spatial()
    image, kernel = np.empty((n, n), np.float32), np.empty((k, k), np.float32)
    if spatial.spatial_fixture(n, k, image, kernel):
        raise MemoryError("image fixture allocation failed")
    out = np.empty_like(image)
    if args.method == "check":
        verify(spatial, image, kernel, out, "seeded")
        if n == 16:
            image.fill(0)
            verify(spatial, image, kernel, out, "zero")
            image[0, 0] = 1
            verify(spatial, image, kernel, out, "corner_impulse")
    else:
        measure(args.method, spatial, image, kernel, out)


if __name__ == "__main__":
    main()
