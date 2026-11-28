// Appended to kernels.metal. Same arithmetic and roots as rfft2048.
// Each dispatch reads or writes the full device-resident intermediate.
kernel void split_load(device const float2 *x [[buffer(0)]],
                       device float2 *z [[buffer(1)]],
                       uint i [[thread_position_in_grid]]) {
    uint local = i & 1023u;
    z[(i - local) + (reverse_bits(local) >> 22)] = x[i];
}
kernel void split_stage(device float2 *z [[buffer(0)]],
                        constant float2 *roots [[buffer(1)]],
                        constant uint &span [[buffer(2)]],
                        uint i [[thread_position_in_grid]]) {
    uint pair = i & 511u, k = pair & (span - 1);
    uint lo = (i / 512u) * 1024 + 2 * pair - k;
    float2 a = z[lo];
    float2 b = cmul(z[lo + span], roots[k * (1024 / span)]);
    z[lo] = a + b; z[lo + span] = a - b;
}
kernel void split_store(device const float2 *input [[buffer(0)]],
                        device float2 *output [[buffer(1)]],
                        constant float2 *roots [[buffer(2)]],
                        uint i [[thread_position_in_grid]]) {
    uint row = i >> 10, k = i & 1023u;
    device const float2 *z = input + 1024 * row;
    device float2 *bins = output + 1025 * row;
    if (k == 0) {
        bins[0] = float2(z[0].x + z[0].y, 0);
        bins[1024] = float2(z[0].x - z[0].y, 0);
    } else {
        float2 a = z[k];
        float2 b = z[1024 - k] * float2(1, -1);
        float2 d = a - b;
        bins[k] = 0.5f * (a + b + cmul(float2(d.y,-d.x), roots[k]));
    }
}
