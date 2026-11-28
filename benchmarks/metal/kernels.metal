#include <metal_stdlib>
using namespace metal;

inline float2 cmul(float2 x, float2 y) {
    return float2(fma(-x.y, y.y, x.x * y.x), fma(x.y, y.x, x.x * y.y));
}

// One threadgroup completes one real 2048-point forward transform. 1024
// pairs of even/odd samples share an 8 KiB array across all ten butterflies.
kernel void rfft2048(device const float2 *input [[buffer(0)]],
                     device float2 *output [[buffer(1)]],
                     constant float2 *roots [[buffer(2)]],
                     uint tid [[thread_index_in_threadgroup]],
                     uint3 group [[threadgroup_position_in_grid]]) {
    threadgroup float2 z[1024];
    uint row = group.x;
    for (uint i = tid; i < 1024; i += 256) {
        z[reverse_bits(i) >> 22] = input[row * 1024 + i];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint span = 1; span < 1024; span *= 2) {
        for (uint pair = tid; pair < 512; pair += 256) {
            uint k = pair & (span - 1);
            uint lo = 2 * pair - k;
            float2 a = z[lo];
            float2 b = cmul(z[lo + span], roots[k * (1024 / span)]);
            z[lo] = a + b;
            z[lo + span] = a - b;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    device float2 *bins = output + 1025 * row;
    if (tid == 0) {
        bins[0] = float2(z[0].x + z[0].y, 0);
        bins[1024] = float2(z[0].x - z[0].y, 0);
    }
    for (uint k = tid + 1; k < 1024; k += 256) {
        float2 a = z[k];
        float2 b = z[1024 - k] * float2(1, -1);
        float2 d = a - b;
        bins[k] = 0.5f * (a + b + cmul(float2(d.y, -d.x), roots[k]));
    }
}

constant uint prime = 998244353u;
inline uint addp(uint a, uint b) {
    uint sum = a + b;
    return min(sum, sum - prime);
}
inline uint subp(uint a, uint b) {
    uint diff = a - b;
    return min(diff, diff + prime);
}

// One SIMD group owns a 256-point row. Five axes shuffle between 32 lanes,
// three axes combine the eight registers per lane. Every input is checked.
kernel void wht256(device const uint *input [[buffer(0)]],
                   device uint *output [[buffer(1)]],
                   constant uint &rows [[buffer(2)]],
                   device atomic_uint *invalid [[buffer(3)]],
                   uint tid [[thread_position_in_grid]],
                   ushort lane [[thread_index_in_simdgroup]]) {
    uint row = tid >> 5;
    if (row >= rows) return;
    uint offset = row * 256 + lane;
    uint v[8];
    bool bad = false;
    for (uint i = 0; i < 8; ++i) {
        v[i] = input[offset + 32 * i];
        bad |= v[i] >= prime;
    }
    if (simd_any(bad)) {
        if (lane == 0) atomic_store_explicit(invalid, 1u, memory_order_relaxed);
        return;
    }
    for (ushort mask = 1; mask < 32; mask *= 2) {
        for (uint i = 0; i < 8; ++i) {
            uint other = simd_shuffle_xor(v[i], mask);
            v[i] = (lane & mask) ? subp(other, v[i]) : addp(v[i], other);
        }
    }
    for (uint step = 1; step < 8; step *= 2) {
        for (uint pair = 0; pair < 4; ++pair) {
            uint low = 2 * pair - (pair & (step - 1));
            uint a = v[low], b = v[low + step];
            v[low] = addp(a, b);
            v[low + step] = subp(a, b);
        }
    }
    for (uint i = 0; i < 8; ++i) output[offset + 32 * i] = v[i];
}
