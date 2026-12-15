/// z-score const for a two-sided 95% confint
pub const WILSON_Z_95: f64 = 1.959963984540054;

/// Wilson score confidence interval for a binomial proportion
pub fn wilson_interval(successes: usize, n: usize, z: f64) -> (f64, f64) {
    if n == 0 {
        return (0.0, 0.0);
    }
    let n = n as f64;
    let p = successes as f64 / n;
    let z2 = z * z;
    let denom = 1.0 + z2 / n;
    let center = (p + z2 / (2.0 * n)) / denom;
    let margin = (z / denom) * (p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt();
    ((center - margin).max(0.0), (center + margin).min(1.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-4, "expected {b}, got {a}");
    }

    #[test]
    fn test_wilson_reference_values() {
        // Known ref: 8 out of 10 at 95% -> ~(0.4901, 0.9433)
        let (lo, hi) = wilson_interval(8, 10, WILSON_Z_95);
        approx(lo, 0.490_1);
        approx(hi, 0.943_3);
    }

    #[test]
    fn test_wilson_contains_point_estimate() {
        for &(s, n) in &[(1usize, 5usize), (50, 100), (999, 1000), (3, 7)] {
            let p = s as f64 / n as f64;
            let (lo, hi) = wilson_interval(s, n, WILSON_Z_95);
            assert!(lo <= p && p <= hi, "p={p} not in [{lo}, {hi}]");
            assert!((0.0..=1.0).contains(&lo) && (0.0..=1.0).contains(&hi));
        }
    }

    #[test]
    fn test_wilson_edges() {
        // p = 0: lower bd pinned at 0, high bd positive
        let (lo, hi) = wilson_interval(0, 20, WILSON_Z_95);
        approx(lo, 0.0);
        assert!(hi > 0.0 && hi < 1.0);

        // p = 1: high bound pinned at 1, low bound below 1
        let (lo, hi) = wilson_interval(20, 20, WILSON_Z_95);
        approx(hi, 1.0);
        assert!(lo < 1.0 && lo > 0.0);

        // n = 0: degenerate
        assert_eq!(wilson_interval(0, 0, WILSON_Z_95), (0.0, 0.0));
    }

    #[test]
    fn test_wilson_widens_as_n_shrinks() {
        // Same prop (0.9), fewer trials, wider interval
        let (lo_small, hi_small) = wilson_interval(9, 10, WILSON_Z_95);
        let (lo_large, hi_large) = wilson_interval(900, 1000, WILSON_Z_95);
        assert!(hi_small - lo_small > hi_large - lo_large);
    }
}
