use fft_research::{
    Error, MODULUS, direct,
    kernels::Cpu,
    wht_kernel::{WhtPlan, WhtSchedule},
};
use std::collections::HashSet;

#[test]
fn every_axis_order_matches_the_direct_character_sum() {
    let input = (0..256 * 9)
        .map(|i: u32| match i % 5 {
            0 => 0,
            1 => MODULUS - 1,
            _ => i.wrapping_mul(3_155_921_847) % MODULUS,
        })
        .collect::<Vec<_>>();
    let mut expected = vec![0; input.len()];
    for (src, dst) in input
        .as_chunks::<256>()
        .0
        .iter()
        .zip(expected.as_chunks_mut::<256>().0)
    {
        direct(src, dst).unwrap();
    }
    let mut got = vec![0; input.len()];
    let mut seen = HashSet::new();
    for schedule in WhtSchedule::all() {
        assert!(seen.insert(schedule));
        assert_eq!(WhtSchedule::from_axes(schedule.axes()), Some(schedule));
        WhtPlan::with_schedule(schedule, Cpu::Auto)
            .transform(&input, &mut got)
            .unwrap();
        assert_eq!(got, expected, "{schedule:?}");
    }
    assert_eq!(seen.len(), 2520);
    assert!(seen.contains(&WhtSchedule::CONTRACTED));
    assert!(seen.contains(&WhtSchedule::CLASSICAL));
}

#[test]
fn selection_replays_and_rejects_invalid_inputs() {
    assert!(WhtSchedule::from_axes([0; 8]).is_none());
    assert!(WhtSchedule::from_axes([0, 1, 2, 3, 4, 5, 6, 8]).is_none());
    assert_eq!(
        WhtSchedule::from_axes([1, 0, 3, 2, 5, 4, 6, 7]),
        Some(WhtSchedule::CLASSICAL)
    );
    for invalid in [&[][..], &[0; 255]] {
        assert!(matches!(
            WhtPlan::tune(Cpu::Auto, invalid),
            Err(Error::InvalidLength)
        ));
    }
    assert!(matches!(
        WhtPlan::tune(Cpu::Auto, &[MODULUS; 256]),
        Err(Error::NoncanonicalInput)
    ));
    let mut train = [0; 256];
    train[88] = MODULUS - 1;
    let mut plan = WhtPlan::tune(Cpu::Scalar, &train).unwrap();
    let test = std::array::from_fn::<_, 256, _>(|i| i as u32);
    let mut actual = [0; 256];
    let mut expected = [0; 256];
    direct(&test, &mut expected).unwrap();
    plan.transform(&test, &mut actual).unwrap();
    assert_eq!(actual, expected);
    let mut replay = WhtPlan::with_schedule(plan.schedule(), Cpu::Auto);
    replay.transform(&test, &mut actual).unwrap();
    assert_eq!(actual, expected);
    replay.transform(&[], &mut []).unwrap();
}

#[test]
fn recursive_squares_match_all_sixteen_axes() {
    use fft_research::{classical_in_place, wht_kernel::WHT_SQUARE_LEN as LEN};
    let src: Vec<_> = (0..2 * LEN)
        .map(|i| match i % 5 {
            0 => 0,
            1 => MODULUS - 1,
            _ => (i as u32).wrapping_mul(7_927_901) % MODULUS,
        })
        .collect();
    let mut expected = src.clone();
    for row in expected.as_chunks_mut::<LEN>().0 {
        classical_in_place(row).unwrap();
    }
    let mut scratch = vec![0; LEN + 1];
    let mut output = vec![u32::MAX; src.len()];
    for cpu in [Cpu::Scalar, Cpu::Auto] {
        let axes = WhtSchedule::from_axes([0, 6, 2, 5, 3, 7, 1, 4]).unwrap();
        let mut plan = WhtPlan::with_schedule(axes, cpu);
        plan.transform_squares(&src, &mut output, &mut scratch)
            .unwrap();
        assert_eq!(output, expected);
        assert_eq!(scratch[LEN], 0);
        assert!(matches!(
            plan.transform_squares(&src, &mut output, &mut scratch[..LEN - 1]),
            Err(Error::InsufficientScratch)
        ));
        assert!(matches!(
            plan.transform_squares(&src[1..], &mut output, &mut scratch),
            Err(Error::InvalidLength)
        ));
        let mut bad = src.clone();
        bad[LEN] = MODULUS;
        assert!(matches!(
            plan.transform_squares(&bad, &mut output, &mut scratch),
            Err(Error::NoncanonicalInput)
        ));
        assert_eq!(output, expected);
        plan.transform_squares(&[], &mut [], &mut []).unwrap();
    }
}
