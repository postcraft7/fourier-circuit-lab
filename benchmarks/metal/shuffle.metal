// Appended to kernels.metal. Each lane owns four adjacent DIT slots.
template <ushort Mask, bool UseQuad>
inline void fft_shuffle_stage(thread float2 (&v)[4], uint lane, constant float2 *roots) {
    const bool upper = (lane & Mask) != 0;
    const uint root_base = (lane & (Mask - 1)) * (1024 / Mask);
    for (uint i = 0; i < 4; ++i) {
        const float2 partner = UseQuad && Mask < 4 ? quad_shuffle_xor(v[i], Mask & 3)
                                                  : simd_shuffle_xor(v[i], Mask);
        const float2 a = upper ? partner : v[i];
        const float2 b = upper ? v[i] : partner;
        const float2 w = roots[root_base + i * (256 / Mask)];
        v[i] = a + cmul(b, upper ? -w : w);
    }
}

template <bool UseQuad>
inline void rfft2048_shuffle_impl(device const float2 *input, device float2 *bins,
                                  constant float2 *roots, threadgroup float2 *z,
                                  uint tid, uint lane) {
    // Gather straight into registers in bit-reversed order. Lane bits select
    // slots 2..6, the SIMD-group selects slots 7..9.
    const uint index = reverse_bits(tid) >> 24;
    const float2 x0 = input[index];
    const float2 x1 = input[index + 512];
    const float2 x2 = input[index + 256];
    const float2 x3 = input[index + 768];
    const float2 a = x0 + x1, b = x0 - x1;
    const float2 c = x2 + x3, d = x2 - x3;
    const float2 q = float2(d.y, -d.x);
    float2 v[4] = {a + c, b + q, a - c, b - q};

    fft_shuffle_stage<1, UseQuad>(v, lane, roots);
    fft_shuffle_stage<2, UseQuad>(v, lane, roots);
    fft_shuffle_stage<4, UseQuad>(v, lane, roots);
    fft_shuffle_stage<8, UseQuad>(v, lane, roots);
    fft_shuffle_stage<16, UseQuad>(v, lane, roots);

    for (uint i = 0; i < 4; ++i)
        z[4 * tid + i] = v[i];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // All three remaining stages combine values at the same offset in
    // eight FFT128s. One thread owns the entire column through these stages.
    if (tid < 128) {
        float2 column[8];
        for (uint i = 0; i < 8; ++i)
            column[i] = z[128 * i + tid];

        #pragma unroll
        for (uint span = 1; span < 8; span *= 2) {
            #pragma unroll
            for (uint k = 0; k < span; ++k) {
                const float2 w = roots[(128 * k + tid) * (8 / span)];
                #pragma unroll
                for (uint low = k; low < 8; low += 2 * span) {
                    const float2 left = column[low];
                    const float2 right = cmul(column[low + span], w);
                    column[low] = left + right;
                    column[low + span] = left - right;
                }
            }
        }
        for (uint i = 0; i < 8; ++i)
            z[128 * i + tid] = column[i];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // Same packed-to-real reconstruction and natural bin order as rfft2048.
    if (tid == 0) {
        bins[0] = float2(z[0].x + z[0].y, 0);
        bins[1024] = float2(z[0].x - z[0].y, 0);
    }
    for (uint k = tid + 1; k < 1024; k += 256) {
        const float2 left = z[k];
        const float2 right = z[1024 - k] * float2(1, -1);
        const float2 diff = left - right;
        bins[k] = 0.5f * (left + right + cmul(float2(diff.y, -diff.x), roots[k]));
    }
}

kernel void rfft2048_simd(device const float2 *input [[buffer(0)]],
                         device float2 *output [[buffer(1)]],
                         constant float2 *roots [[buffer(2)]],
                         uint tid [[thread_index_in_threadgroup]],
                         uint3 group [[threadgroup_position_in_grid]],
                         ushort lane [[thread_index_in_simdgroup]]) {
    threadgroup float2 z[1024];
    rfft2048_shuffle_impl<false>(input + 1024 * group.x, output + 1025 * group.x, roots, z, tid, lane);
}

kernel void rfft2048_quad(device const float2 *input [[buffer(0)]],
                         device float2 *output [[buffer(1)]],
                         constant float2 *roots [[buffer(2)]],
                         uint tid [[thread_index_in_threadgroup]],
                         uint3 group [[threadgroup_position_in_grid]],
                         ushort lane [[thread_index_in_simdgroup]]) {
    threadgroup float2 z[1024];
    rfft2048_shuffle_impl<true>(input + 1024 * group.x, output + 1025 * group.x, roots, z, tid, lane);
}
