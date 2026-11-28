//! Named instantiations for offline assembly inspection. Enabled only by assembly-audit.
use super::engine::sixteen;
use super::{
    Complex as C, Core,
    lanes::{Lane, Scalar, arch},
    leaf::{self, Leaf, Weights},
};
macro_rules! references {
    ($t:ty, $fft:ident, $newton:ident) => {
        #[unsafe(no_mangle)]
        #[inline(never)]
        fn $fft(p: &super::Fft<$t>, x: &mut [C<$t>; 8]) {
            p.apply(x, false);
        }
        #[unsafe(no_mangle)]
        #[inline(never)]
        fn $newton(p: &super::Newton<8, $t>, x: &mut [C<$t>; 8]) {
            p.apply(x);
        }
    };
}
references!(
    f32,
    p5_probe_f32_reference_classical,
    p5_probe_f32_reference_newton
);
references!(
    f64,
    p5_probe_f64_reference_classical,
    p5_probe_f64_reference_newton
);
macro_rules! probes {
    ($t:ty,$v:ty,$class:ident,$newton:ident,$single:ident,$cross:ident,$fused:ident,$fused_class:ident) => {
        #[unsafe(no_mangle)]
        #[inline(never)]
        fn $class(x: &mut [C<$t>; 8]) {
            leaf::single::<Scalar<$t>>(x, Leaf::Classical);
        }
        #[unsafe(no_mangle)]
        #[inline(never)]
        fn $newton(x: &mut [C<$t>; 8], w: &Weights<$t>) {
            leaf::single::<Scalar<$t>>(x, Leaf::Triangles(w));
        }
        #[unsafe(no_mangle)]
        #[inline(never)]
        #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
        #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
        fn $single(x: &mut [C<$t>; 8], w: &Weights<$t>) {
            leaf::single::<$v>(x, Leaf::Triangles(w));
        }
        #[unsafe(no_mangle)]
        #[inline(never)]
        #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
        #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
        fn $cross(x: &mut [$t; 16 * <$v as Lane>::WIDTH], w: &Weights<$t>) {
            let width = <$v as Lane>::WIDTH;
            let a = std::array::from_fn(|i| C {
                re: <$v>::gather(|k| x[2 * i * width + k]),
                im: <$v>::gather(|k| x[(2 * i + 1) * width + k]),
            });
            for (i, z) in leaf::newton(a, w).into_iter().enumerate() {
                z.re.scatter(|j, v| x[2 * i * width + j] = v);
                z.im.scatter(|j, v| x[(2 * i + 1) * width + j] = v);
            }
        }
        #[unsafe(no_mangle)]
        #[inline(never)]
        #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
        #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
        fn $fused(c: &Core<$t>, src: &[C<$t>], dst: &mut [C<$t>]) {
            sixteen::<$v>(src, dst, &c.offsets, &c.roots, true, false);
        }
        #[unsafe(no_mangle)]
        #[inline(never)]
        #[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
        #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
        fn $fused_class(c: &Core<$t>, src: &[C<$t>], dst: &mut [C<$t>]) {
            sixteen::<$v>(src, dst, &c.offsets, &c.roots, false, false);
        }
    };
}
probes!(
    f32,
    arch::F32,
    p5_probe_f32_classical,
    p5_probe_f32_newton,
    p5_probe_f32_within,
    p5_probe_f32_across,
    p5_probe_f32_fused,
    p5_probe_f32_fused_classical
);
probes!(
    f64,
    arch::F64,
    p5_probe_f64_classical,
    p5_probe_f64_newton,
    p5_probe_f64_within,
    p5_probe_f64_across,
    p5_probe_f64_fused,
    p5_probe_f64_fused_classical
);
