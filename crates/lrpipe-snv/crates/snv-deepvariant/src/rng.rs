//! The two random generators DeepVariant draws with, reproduced draw for draw: numpy's legacy
//! `RandomState`, which chooses the reads a crowded region keeps, and libstdc++'s `std::shuffle`
//! over `std::mt19937_64`, which chooses the reads an image shows.

/// numpy's `RandomState`: MT19937 seeded with one integer.
#[derive(Clone)]
pub struct NumpyRandom {
    state: [u32; Self::N],
    next: usize,
}

impl std::fmt::Debug for NumpyRandom {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("NumpyRandom").field("next", &self.next).finish_non_exhaustive()
    }
}

impl NumpyRandom {
    const N: usize = 624;
    const M: usize = 397;

    /// `numpy.random.RandomState(seed)`.
    #[must_use]
    pub fn new(seed: u32) -> Self {
        let mut state = [seed; Self::N];
        for i in 1..Self::N {
            let previous = state[i - 1];
            state[i] = 1_812_433_253_u32.wrapping_mul(previous ^ (previous >> 30)).wrapping_add(i as u32);
        }
        Self { state, next: Self::N }
    }

    fn next_u32(&mut self) -> u32 {
        if self.next == Self::N {
            for i in 0..Self::N {
                let y = (self.state[i] & 0x8000_0000) | (self.state[(i + 1) % Self::N] & 0x7fff_ffff);
                let twist = if y & 1 == 0 { 0 } else { 0x9908_b0df };
                self.state[i] = self.state[(i + Self::M) % Self::N] ^ (y >> 1) ^ twist;
            }
            self.next = 0;
        }
        let mut y = self.state[self.next];
        self.next += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^ (y >> 18)
    }

    /// `randint(0, bound)`: numpy masks a draw to the bits the largest value needs and draws again
    /// while it is too large, and draws nothing when only 0 is possible.
    ///
    /// # Panics
    ///
    /// If `bound` is 0, as numpy raises.
    pub fn below(&mut self, bound: u32) -> u32 {
        let largest = bound.checked_sub(1).expect("randint needs a value to choose");
        if largest == 0 {
            return 0;
        }
        let mask = u32::MAX >> largest.leading_zeros();
        loop {
            let value = self.next_u32() & mask;
            if value <= largest {
                return value;
            }
        }
    }
}

/// C++'s `std::mt19937_64`.
struct Mt19937x64 {
    state: [u64; Self::N],
    next: usize,
}

impl Mt19937x64 {
    const N: usize = 312;
    const M: usize = 156;

    fn new(seed: u64) -> Self {
        let mut state = [seed; Self::N];
        for i in 1..Self::N {
            let previous = state[i - 1];
            state[i] = 6_364_136_223_846_793_005_u64.wrapping_mul(previous ^ (previous >> 62)).wrapping_add(i as u64);
        }
        Self { state, next: Self::N }
    }

    fn next_u64(&mut self) -> u64 {
        if self.next == Self::N {
            for i in 0..Self::N {
                let y = (self.state[i] & 0xffff_ffff_8000_0000) | (self.state[(i + 1) % Self::N] & 0x7fff_ffff);
                let twist = if y & 1 == 0 { 0 } else { 0xb502_6f5a_a966_19e9 };
                self.state[i] = self.state[(i + Self::M) % Self::N] ^ (y >> 1) ^ twist;
            }
            self.next = 0;
        }
        let mut y = self.state[self.next];
        self.next += 1;
        y ^= (y >> 29) & 0x5555_5555_5555_5555;
        y ^= (y << 17) & 0x71d6_7fff_eda6_0000;
        y ^= (y << 37) & 0xfff7_eee0_0000_0000;
        y ^ (y >> 43)
    }

    /// libstdc++'s `uniform_int_distribution{0, range - 1}` (GCC 11 on): Lemire's method.
    fn below(&mut self, range: u64) -> u64 {
        let mut product = u128::from(self.next_u64()) * u128::from(range);
        if (product as u64) < range {
            let threshold = range.wrapping_neg() % range;
            while (product as u64) < threshold {
                product = u128::from(self.next_u64()) * u128::from(range);
            }
        }
        (product >> 64) as u64
    }
}

/// `0..n` as `std::shuffle(begin, end, std::mt19937_64(seed))` leaves it: libstdc++ takes the
/// places of two elements from each draw.
#[must_use]
pub fn shuffled(n: usize, seed: u64) -> Vec<u32> {
    let mut order: Vec<u32> = (0..n as u32).collect();
    if n == 0 {
        return order;
    }
    let mut random = Mt19937x64::new(seed);
    let mut i = 1;
    if n.is_multiple_of(2) {
        order.swap(1, random.below(2) as usize);
        i = 2;
    }
    while i < n {
        let (first, second) = (i as u64 + 1, i as u64 + 2);
        let both = random.below(first * second);
        order.swap(i, (both / second) as usize);
        order.swap(i + 1, (both % second) as usize);
        i += 2;
    }
    order
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numpy_random_draws_what_numpy_does() {
        // `r = numpy.random.RandomState(609314161); [r.randint(0, n) for n in ...]`, numpy 1.24.3.
        let mut random = NumpyRandom::new(609_314_161);
        let drawn = [1501, 1502, 1503, 1504, 2000, 4097, 1, 2, 10].map(|n| random.below(n));
        assert_eq!(drawn, [661, 933, 1258, 618, 376, 2931, 0, 1, 0]);
    }

    #[test]
    fn shuffled_is_libstdcxxs_shuffle() {
        // `std::shuffle(v.begin(), v.end(), std::mt19937_64(2101079370))`, g++ 15.
        let seed = 2_101_079_370;
        assert_eq!(shuffled(0, seed), []);
        assert_eq!(shuffled(1, seed), [0]);
        assert_eq!(shuffled(2, seed), [0, 1]);
        assert_eq!(shuffled(7, seed), [3, 5, 0, 2, 1, 4, 6]);
        assert_eq!(shuffled(10, seed), [2, 8, 0, 7, 3, 1, 4, 5, 9, 6]);
        let digest =
            shuffled(200, seed).iter().fold(0_u64, |h, &x| h.wrapping_mul(1_000_003).wrapping_add(u64::from(x)));
        assert_eq!(digest, 6_299_234_758_979_733_570);
    }
}
