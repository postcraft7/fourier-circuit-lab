// Included only in the temporary, instrumented PR checkout.
use std::{cell::Cell, time::Instant};
thread_local! {
    static LENGTH: Cell<usize> = const { Cell::new(0) };
    static TOTALS: Cell<[u64; 5]> = const { Cell::new([0; 5]) };
}

pub fn begin(n: usize) {
    LENGTH.set(n);
    TOTALS.set([0; 5]);
}
pub fn totals() -> [u64; 5] {
    TOTALS.get()
}
pub(super) fn outer(n: usize) -> Option<Instant> {
    (LENGTH.get() == n).then(Instant::now)
}
#[inline(always)]
pub fn stamp(slot: usize, last: Instant) -> Instant {
    let now = Instant::now();
    let mut sums = TOTALS.get();
    sums[slot] += (now - last).as_nanos() as u64;
    TOTALS.set(sums);
    now
}
