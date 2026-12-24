use crate::Float;

use ndarray::Array1;
use thiserror::Error;

/// Error types for Bayesian Blocks algorithm
#[derive(Error, Debug)]
pub enum BayesianBlocksError {
    #[error("input data must have at least {0} points, got {1}")]
    InsufficientData(usize, usize),
    #[error("prior parameter p0 must be in (0, 1), got {0}")]
    InvalidP0(f64),
    #[error("prior parameter gamma must be positive, got {0}")]
    InvalidGamma(f64),
    #[error("ncp_prior must be non-negative, got {0}")]
    InvalidNcpPrior(f64),
}

/// Constants for the p0-to-ncp_prior conversion from Scargle et al. 2013.
///
/// From Section 3.3, Eq. 21 of "Studies in Astronomical Time Series Analysis. VI.
/// Bayesian Block Representations" (Scargle et al. 2013, ApJ 764:167):
/// <https://doi.org/10.1088/0004-637X/764/2/167>
///
/// The formula is: ncp_prior = 4 - ln(73.53 * p0 * N^(-0.478))
///
/// These constants were determined empirically by the authors through simulations
/// to calibrate the false positive rate for the events fitness function.
mod p0_prior_constants {
    /// Additive constant in the ncp_prior formula
    pub const ADDITIVE: f64 = 4.0;
    /// Multiplicative factor inside the logarithm
    pub const MULTIPLIER: f64 = 73.53;
    /// Exponent for the data size N
    pub const EXPONENT: f64 = -0.478;
}

/// Prior specification for Bayesian Blocks
///
/// Controls the penalty for adding change points. Higher values = fewer blocks.
#[derive(Clone, Debug)]
pub enum Prior<T> {
    /// False alarm probability (typical: 0.05).
    ///
    /// Converted to ncp_prior using empirical calibration from Scargle et al. 2013, Eq. 21:
    /// `ncp_prior = 4 - ln(73.53 * p0 * N^(-0.478))`
    P0(T),
    /// Geometric prior on number of blocks: P(N_blocks) ∝ gamma^N_blocks
    ///
    /// Converted as: `ncp_prior = -ln(gamma)`
    Gamma(T),
    /// Direct specification of the prior penalty per change point
    NcpPrior(T),
}

impl<T: Float> Default for Prior<T> {
    fn default() -> Self {
        Prior::P0(T::from(0.05).unwrap())
    }
}

/// Fitness function type for different data
#[derive(Clone, Copy, Debug, Default)]
pub enum FitnessFunc {
    /// For event data (time series), uses N_k * ln(N_k / T_k)
    /// Based on Eq. 19 from Scargle 2013
    #[default]
    Events,
    /// For point measurements with Gaussian errors
    /// Based on Eq. 41 from Scargle 2013
    PointMeasures,
}

/// Bayesian Blocks algorithm for optimal histogram binning
///
/// Implements the algorithm from Scargle et al. 2013
/// "Studies in Astronomical Time Series Analysis. VI. Bayesian Block Representations"
/// <https://doi.org/10.1088/0004-637X/764/2/167>
///
/// This finds optimal adaptive-width bin edges for histogramming data.
#[derive(Clone, Debug)]
pub struct BayesianBlocks<T> {
    prior: Prior<T>,
    fitness: FitnessFunc,
}

impl<T: Float> Default for BayesianBlocks<T> {
    fn default() -> Self {
        Self {
            prior: Prior::default(),
            fitness: FitnessFunc::default(),
        }
    }
}

impl<T: Float> BayesianBlocks<T> {
    const MIN_DATA_POINTS: usize = 2;

    /// Create a new BayesianBlocks with default settings
    pub fn new() -> Self {
        Self::default()
    }

    /// Set the prior parameter
    pub fn with_prior(mut self, prior: Prior<T>) -> Self {
        self.prior = prior;
        self
    }

    /// Set the fitness function type
    pub fn with_fitness(mut self, fitness: FitnessFunc) -> Self {
        self.fitness = fitness;
        self
    }

    /// Compute ncp_prior from Prior specification
    fn compute_ncp_prior(&self, n: usize) -> Result<T, BayesianBlocksError> {
        match self.prior {
            Prior::P0(p0) => {
                let p0_f64 = p0.to_f64().unwrap();
                if !(0.0..1.0).contains(&p0_f64) || p0_f64 == 0.0 {
                    return Err(BayesianBlocksError::InvalidP0(p0_f64));
                }
                // Scargle et al. 2013, Eq. 21
                let ncp = p0_prior_constants::ADDITIVE
                    - (p0_prior_constants::MULTIPLIER
                        * p0_f64
                        * (n as f64).powf(p0_prior_constants::EXPONENT))
                    .ln();
                Ok(T::from(ncp).unwrap())
            }
            Prior::Gamma(gamma) => {
                let gamma_f64 = gamma.to_f64().unwrap();
                if gamma_f64 <= 0.0 {
                    return Err(BayesianBlocksError::InvalidGamma(gamma_f64));
                }
                Ok(-gamma.ln())
            }
            Prior::NcpPrior(ncp) => {
                let ncp_f64 = ncp.to_f64().unwrap();
                if ncp_f64 < 0.0 {
                    return Err(BayesianBlocksError::InvalidNcpPrior(ncp_f64));
                }
                Ok(ncp)
            }
        }
    }

    /// Find optimal bin edges for event data (time series)
    ///
    /// # Arguments
    /// * `t` - Time values (must be sorted in ascending order)
    ///
    /// # Returns
    /// Array of bin edges defining optimal segmentation
    pub fn find_bins(&self, t: &[T]) -> Result<Array1<T>, BayesianBlocksError> {
        match self.fitness {
            FitnessFunc::Events => self.find_bins_events(t),
            FitnessFunc::PointMeasures => self.find_bins_events(t),
        }
    }

    /// Find optimal bin edges for point measurements with values and errors
    ///
    /// # Arguments
    /// * `t` - Time values (must be sorted in ascending order)
    /// * `x` - Measured values at each time
    /// * `sigma` - Measurement errors (standard deviations)
    ///
    /// # Returns
    /// Array of bin edges defining optimal segmentation
    pub fn find_bins_with_errors(
        &self,
        t: &[T],
        x: &[T],
        sigma: &[T],
    ) -> Result<Array1<T>, BayesianBlocksError> {
        if t.len() < Self::MIN_DATA_POINTS {
            return Err(BayesianBlocksError::InsufficientData(
                Self::MIN_DATA_POINTS,
                t.len(),
            ));
        }

        let n = t.len();
        let ncp_prior = self.compute_ncp_prior(n)?;

        // Compute edges: first point, midpoints between consecutive points, last point
        let edges: Array1<T> = std::iter::once(t[0])
            .chain(t.windows(2).map(|w| T::half() * (w[0] + w[1])))
            .chain(std::iter::once(t[n - 1]))
            .collect();

        // Precompute cumulative sums for fitness calculation
        // a_sum[i] = sum(1/sigma_j^2) for j in 0..i
        // b_sum[i] = sum(x_j/sigma_j^2) for j in 0..i
        let (a_sum, b_sum): (Vec<T>, Vec<T>) = std::iter::once((T::zero(), T::zero()))
            .chain(sigma.iter().zip(x.iter()).scan(
                (T::zero(), T::zero()),
                |(a_acc, b_acc), (&s, &xi)| {
                    let inv_var = T::one() / (s * s);
                    *a_acc += inv_var;
                    *b_acc += xi * inv_var;
                    Some((*a_acc, *b_acc))
                },
            ))
            .unzip();

        // Dynamic programming: best[r] = best fitness ending at position r
        //                      last[r] = start index of best block ending at r
        let (_best, last) = (0..n).fold(
            (vec![T::neg_infinity(); n], vec![0usize; n]),
            |(mut best, mut last), r| {
                // Fitness for block [k..=r]: (b_k^2) / (2 * a_k) where
                // a_k = a_sum[r+1] - a_sum[k], b_k = b_sum[r+1] - b_sum[k]
                let (i_max, max_val) = (0..=r)
                    .map(|k| {
                        let a_k = a_sum[r + 1] - a_sum[k];
                        let b_k = b_sum[r + 1] - b_sum[k];
                        let fitness = if a_k > T::zero() {
                            T::half() * b_k * b_k / a_k
                        } else {
                            T::zero()
                        };
                        let score =
                            fitness - ncp_prior + if k > 0 { best[k - 1] } else { T::zero() };
                        (k, score)
                    })
                    .max_by(|(_, a), (_, b)| a.partial_cmp(b).unwrap())
                    .unwrap();

                last[r] = i_max;
                best[r] = max_val;
                (best, last)
            },
        );

        Ok(Self::backtrack_edges(&edges, &last, n))
    }

    /// Internal: Find bins for event data using functional pruning
    fn find_bins_events(&self, t: &[T]) -> Result<Array1<T>, BayesianBlocksError> {
        if t.len() < Self::MIN_DATA_POINTS {
            return Err(BayesianBlocksError::InsufficientData(
                Self::MIN_DATA_POINTS,
                t.len(),
            ));
        }

        let (edges, n_before) = Self::event_cells(t);
        let n = edges.len() - 1;
        let ncp_prior = self.compute_ncp_prior(n)?;

        let edges_f64: Vec<f64> = edges.iter().map(|e| e.to_f64().unwrap()).collect();
        let last = events_last_blocks(&edges_f64, &n_before, ncp_prior.to_f64().unwrap());

        Ok(Self::backtrack_edges(&edges, &last, n))
    }

    /// Split sorted events into cells of positive width, repeated values share a cell
    ///
    /// Returns cell edges and the number of events before each of them
    fn event_cells(t: &[T]) -> (Array1<T>, Vec<usize>) {
        let (first, last) = (t[0], t[t.len() - 1]);
        let mut edges = vec![first];
        let mut n_before = vec![0];
        for (i, w) in t.windows(2).enumerate() {
            let edge = T::half() * (w[0] + w[1]);
            if w[0] < w[1] && edges[edges.len() - 1] < edge && edge < last {
                edges.push(edge);
                n_before.push(i + 1);
            }
        }
        edges.push(last);
        n_before.push(t.len());
        (edges.into(), n_before)
    }

    /// Backtrack through the `last` array to find change points and extract edges
    fn backtrack_edges(edges: &Array1<T>, last: &[usize], n: usize) -> Array1<T> {
        // Collect change points by backtracking: start at n-1, follow last[] chain
        let mut change_points = vec![n];
        let mut i = n - 1;
        loop {
            change_points.push(last[i]);
            if last[i] == 0 {
                break;
            }
            i = last[i] - 1;
        }
        change_points.reverse();

        change_points.into_iter().map(|idx| edges[idx]).collect()
    }
}

/// Block event rate and its logarithm
#[derive(Clone, Copy)]
struct Rate {
    value: f64,
    ln: f64,
}

impl Rate {
    fn new(value: f64) -> Self {
        Self {
            value,
            ln: value.ln(),
        }
    }

    fn from_ln(ln: f64) -> Self {
        Self {
            value: ln.exp(),
            ln,
        }
    }
}

/// Range of the last block rates for which `start` is the best first cell of this block
///
/// The range spans from `right` of the previous piece to `right` of this one.
#[derive(Clone, Copy)]
struct Piece {
    start: usize,
    right: Rate,
}

/// Fitness of the best segmentation with the last block started at a given cell, as a function of
/// the block rate: `best + n * (1 + ln(rate)) - width * rate`
///
/// The maximum is at `rate = n / width` and equals to `best + n * ln(n / width)`.
#[derive(Clone, Copy)]
struct RateFitness {
    best: f64,
    n: f64,
    width: f64,
}

impl RateFitness {
    fn at(&self, rate: Rate) -> f64 {
        self.best + self.n * (1.0 + rate.ln) - self.width * rate.value
    }

    fn best_rate(&self) -> f64 {
        self.n / self.width
    }

    fn max(&self) -> f64 {
        self.best + self.n * self.best_rate().ln()
    }

    /// Rates at which the fitness equals to `level`, which must be smaller than the maximum
    ///
    /// For `u = ln(rate / best_rate)` it is a solution of `exp(u) - 1 - u = depth`.
    fn crossing(&self, level: f64, side: Side) -> Rate {
        let depth = (self.max() - level) / self.n;
        let sqrt = (2.0 * depth).sqrt();
        let mut u = match side {
            Side::Left => -(depth + sqrt),
            Side::Right => (depth + sqrt).ln_1p(),
        };
        for _ in 0..Self::MAX_NEWTON_STEPS {
            let exp_m1 = u.exp_m1();
            let step = (exp_m1 - u - depth) / exp_m1;
            u -= step;
            if step.abs() <= 1e-12 * u.abs() {
                break;
            }
        }
        Rate::from_ln(self.best_rate().ln() + u)
    }

    const MAX_NEWTON_STEPS: usize = 20;
}

#[derive(Clone, Copy)]
enum Side {
    Left,
    Right,
}

fn push_piece(pieces: &mut Vec<Piece>, piece: Piece) {
    match pieces.last_mut() {
        Some(last) if last.start == piece.start => last.right = piece.right,
        _ => pieces.push(piece),
    }
}

/// For each cell find the first cell of the last block of the best segmentation ending there
///
/// Functional pruning optimal partitioning, Maidstone et al. 2017
/// <https://doi.org/10.1007/s11222-016-9636-3>
///
/// Difference between fitness functions of two block starts doesn't depend on the block end, so a
/// start which is not the best for any rate would never become the best again.
///
/// `edges` must be strictly ascending, `n_before` is the number of events before each edge.
fn events_last_blocks(edges: &[f64], n_before: &[usize], ncp_prior: f64) -> Vec<usize> {
    let n_cells = edges.len() - 1;

    let (min_rate, max_rate) = edges
        .windows(2)
        .zip(n_before.windows(2))
        .map(|(e, n)| (n[1] - n[0]) as f64 / (e[1] - e[0]))
        .fold((f64::INFINITY, 0.0), |(min, max), rate| {
            (f64::min(min, rate), f64::max(max, rate))
        });
    // Blocks are never more sparse or dense than cells, factor of two is for round-off errors
    let leftmost = Rate::new(0.5 * min_rate);
    let rightmost = Rate::new(2.0 * max_rate);

    // best[i] is for the first i cells
    let mut best = vec![0.0];
    let mut last = Vec::with_capacity(n_cells);
    let mut pieces = vec![Piece {
        start: 0,
        right: rightmost,
    }];
    let mut new_pieces = vec![];

    for end in 1..=n_cells {
        let fitness = |start: usize| RateFitness {
            best: best[start],
            n: (n_before[end] - n_before[start]) as f64,
            width: edges[end] - edges[start],
        };

        let mut left = leftmost;
        let (max, max_start) = pieces
            .iter()
            .map(|&Piece { start, right }| {
                let f = fitness(start);
                let max = if (left.value..=right.value).contains(&f.best_rate()) {
                    f.max()
                } else {
                    f64::max(f.at(left), f.at(right))
                };
                left = right;
                (max, start)
            })
            .max_by(|a, b| a.partial_cmp(b).unwrap())
            .unwrap();
        let level = max - ncp_prior;
        last.push(max_start);

        // New start gives the same fitness for any rate, use it where it is better than others
        new_pieces.clear();
        let mut left = leftmost;
        for &piece in &pieces {
            let Piece { start, right } = piece;
            let new_piece = Piece { start: end, right };
            let f = fitness(start);
            let left_is_new = f.at(left) < level;
            let right_is_new = f.at(right) < level;
            let has_max = (left.value..=right.value).contains(&f.best_rate());

            if left_is_new && right_is_new && !(has_max && f.max() > level) {
                push_piece(&mut new_pieces, new_piece);
            } else {
                if left_is_new {
                    let right = f.crossing(level, Side::Left);
                    if left.ln < right.ln && right.ln < piece.right.ln {
                        push_piece(&mut new_pieces, Piece { start: end, right });
                    }
                }
                if right_is_new {
                    let right = f.crossing(level, Side::Right);
                    if left.ln < right.ln && right.ln < piece.right.ln {
                        push_piece(&mut new_pieces, Piece { start, right });
                    }
                    push_piece(&mut new_pieces, new_piece);
                } else {
                    push_piece(&mut new_pieces, piece);
                }
            }
            left = right;
        }
        std::mem::swap(&mut pieces, &mut new_pieces);
        best.push(level);
    }

    last
}

/// Convenience function to compute Bayesian Blocks bin edges for event data
///
/// # Arguments
/// * `t` - Time values (must be sorted in ascending order)
/// * `p0` - False alarm probability (typical: 0.05). Lower values = fewer blocks.
///
/// # Returns
/// Array of bin edges defining optimal segmentation
///
/// # Example
/// ```
/// use light_curve_dmdt::bayesian_blocks;
///
/// let times: Vec<f64> = (0..100).map(|i| i as f64).collect();
/// let edges = bayesian_blocks(&times, 0.05).unwrap();
/// ```
pub fn bayesian_blocks<T: Float>(t: &[T], p0: f64) -> Result<Array1<T>, BayesianBlocksError> {
    BayesianBlocks::new()
        .with_prior(Prior::P0(T::from(p0).unwrap()))
        .find_bins(t)
}

/// Convenience function to compute Bayesian Blocks bin edges for point measurements
///
/// # Arguments
/// * `t` - Time values (must be sorted in ascending order)
/// * `x` - Measured values
/// * `sigma` - Measurement errors
/// * `p0` - False alarm probability (typical: 0.05)
///
/// # Returns
/// Array of bin edges defining optimal segmentation
pub fn bayesian_blocks_with_errors<T: Float>(
    t: &[T],
    x: &[T],
    sigma: &[T],
    p0: f64,
) -> Result<Array1<T>, BayesianBlocksError> {
    BayesianBlocks::new()
        .with_prior(Prior::P0(T::from(p0).unwrap()))
        .with_fitness(FitnessFunc::PointMeasures)
        .find_bins_with_errors(t, x, sigma)
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_abs_diff_eq;

    /// Test against astropy.stats.bayesian_blocks reference implementation
    ///
    /// Generated with:
    /// ```python
    /// from astropy.stats import bayesian_blocks
    /// import numpy as np
    /// t = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    /// edges = bayesian_blocks(t, fitness='events', p0=0.05)
    /// # Result: [0.0, 4.0]
    /// ```
    #[test]
    fn test_astropy_simple_uniform() {
        let t: Vec<f64> = vec![0.0, 1.0, 2.0, 3.0, 4.0];
        let edges = bayesian_blocks(&t, 0.05).unwrap();

        // astropy returns [0.0, 4.0] for this uniform data
        assert_eq!(edges.len(), 2);
        assert_abs_diff_eq!(edges[0], 0.0, epsilon = 1e-10);
        assert_abs_diff_eq!(edges[1], 4.0, epsilon = 1e-10);
    }

    /// Test rate change detection against astropy reference
    ///
    /// Generated with:
    /// ```python
    /// from astropy.stats import bayesian_blocks
    /// import numpy as np
    /// t_sparse = np.arange(0, 50, 2.0)  # 25 points
    /// t_dense = 50.0 + np.arange(0, 25, 0.5)  # 50 points
    /// t = np.concatenate([t_sparse, t_dense])
    /// edges = bayesian_blocks(t, fitness='events', p0=0.05)
    /// # Result: [0.0, 50.25, 74.5]
    /// ```
    #[test]
    fn test_astropy_rate_change() {
        let t_sparse: Vec<f64> = (0..25).map(|i| i as f64 * 2.0).collect();
        let t_dense: Vec<f64> = (0..50).map(|i| 50.0 + i as f64 * 0.5).collect();
        let t: Vec<f64> = t_sparse.into_iter().chain(t_dense).collect();

        let edges = bayesian_blocks(&t, 0.05).unwrap();

        // astropy returns [0.0, 50.25, 74.5]
        assert_eq!(edges.len(), 3);
        assert_abs_diff_eq!(edges[0], 0.0, epsilon = 1e-10);
        assert_abs_diff_eq!(edges[1], 50.25, epsilon = 1e-10);
        assert_abs_diff_eq!(edges[2], 74.5, epsilon = 1e-10);
    }

    /// Test multiple rate changes with random exponential inter-arrival times
    ///
    /// Generated with:
    /// ```python
    /// from astropy.stats import bayesian_blocks
    /// import numpy as np
    /// np.random.seed(12345)
    /// t1 = np.cumsum(np.random.exponential(2.0, 20))   # sparse
    /// t2 = t1[-1] + np.cumsum(np.random.exponential(0.2, 50))  # dense
    /// t3 = t2[-1] + np.cumsum(np.random.exponential(1.0, 30))  # medium
    /// t4 = t3[-1] + np.cumsum(np.random.exponential(0.1, 40))  # very dense
    /// t5 = t4[-1] + np.cumsum(np.random.exponential(2.0, 15))  # sparse
    /// t = np.concatenate([t1, t2, t3, t4, t5])  # 155 points
    /// edges = bayesian_blocks(t, fitness='events', p0=0.05)
    /// # Result: [5.307581266203497, 53.239980266372605, 62.61264694436444,
    /// #          97.54236895054804, 101.30978023449266, 122.23210449952599]
    /// ```
    #[test]
    fn test_astropy_multiple_rate_changes() {
        // Data generated with numpy seed 12345, exponential inter-arrival times
        // 5 segments with different rates: sparse, dense, medium, very dense, sparse
        #[rustfmt::skip]
        let t: Vec<f64> = vec![
            5.307581266203497, 6.068274403308239, 6.474757270255482, 6.932477687250978,
            8.609864460185337, 10.420292585694371, 17.09755593130242, 19.21543792118295,
            21.979298815172523, 24.099447071503565, 26.85383731576336, 33.35801682141459,
            33.3748641768192, 33.59995756290743, 34.30960720091449, 36.4462264733283,
            39.7657167284955, 43.87991730106665, 50.56469514526944, 53.137125175737545,
            53.342835357007665, 53.59561787055874, 53.721689536105906, 53.80047136658896,
            53.916308179428626, 54.17794466685293, 55.201630617396646, 55.4275730267874,
            55.74048746488349, 55.7779738050271, 55.783417065447544, 56.105675234984766,
            56.57377944084146, 56.5787765950909, 56.71413190517775, 56.8635491911737,
            57.04499854678194, 57.05566974559849, 57.50659933373217, 57.767185792927286,
            58.10832050953078, 58.24703906662997, 58.57938478512669, 58.599563005635055,
            58.64898623897436, 58.70886135725444, 58.835123476259795, 58.958128691587284,
            59.20536576560127, 59.24458163961094, 59.396204082132456, 59.43292669512756,
            59.72583316407021, 60.25252530558545, 60.440587519405575, 60.47313448518226,
            60.60765705867624, 60.70240958097797, 61.07997743381067, 61.56401982640092,
            61.66087237901336, 61.73668450890525, 61.90473300849524, 61.946339182320926,
            61.97323790627908, 62.20592939286951, 62.52742407947449, 62.6978698092544,
            63.42196435607326, 63.623018461679756, 65.81604737643377, 66.50006586806607,
            66.93333885086484, 68.18590812802542, 68.88694458010607, 69.14265988644428,
            69.42366356276614, 70.99773770998637, 71.68127603286247, 74.14748270304425,
            77.05468836919223, 77.81661179396569, 78.10762286078548, 79.38367206498523,
            79.84165031191702, 80.53209802514178, 80.78902466204016, 81.22530828972333,
            82.2775670564914, 82.65289037015404, 84.11708334356412, 85.63959660655422,
            87.55291022299984, 90.54675907434721, 90.66028944165583, 93.0763272144564,
            93.48588342258243, 95.23677215693041, 97.52054172847903, 97.56419617261705,
            97.58598627922169, 97.62087131736953, 97.71948897128513, 97.72850585476844,
            97.74393117558817, 97.81646237610273, 97.93336842535668, 98.12759816121451,
            98.23182939581001, 98.31896559609174, 98.44313858610153, 98.47222956128866,
            98.70264788170063, 98.76104016035414, 98.76311359058619, 99.0841572788896,
            99.18977735636489, 99.26176883207633, 99.3764513547112, 99.44369573113632,
            99.70472934686781, 99.77727154671807, 99.78476113145742, 99.86858034539559,
            99.96409472442583, 100.24804674407474, 100.30172321846533, 100.33243553151979,
            100.34268235346529, 100.40920525238202, 100.47169110914989, 100.47471222029486,
            100.59321995294101, 100.71943210461076, 100.85029561776267, 100.90379908519502,
            100.90532048448405, 101.14498276598823, 101.30075212906631, 101.31880833991902,
            102.06902729935364, 103.95709798583573, 104.86375379383317, 105.20305080830151,
            105.59338740844815, 109.64162316865242, 110.32687047600062, 112.08668982578278,
            113.29694366278294, 114.35620680799195, 118.64113043755563, 121.00104422060056,
            121.65603491461323, 121.78925540583015, 122.23210449952599,
        ];

        let edges = bayesian_blocks(&t, 0.05).unwrap();

        // astropy returns 6 edges (5 blocks) for this 155-point dataset
        assert_eq!(edges.len(), 6, "Expected 6 edges, got {}", edges.len());
        assert_abs_diff_eq!(edges[0], 5.307581266203497, epsilon = 1e-9);
        assert_abs_diff_eq!(edges[1], 53.239980266372605, epsilon = 1e-9);
        assert_abs_diff_eq!(edges[2], 62.61264694436444, epsilon = 1e-9);
        assert_abs_diff_eq!(edges[3], 97.54236895054804, epsilon = 1e-9);
        assert_abs_diff_eq!(edges[4], 101.30978023449266, epsilon = 1e-9);
        assert_abs_diff_eq!(edges[5], 122.23210449952599, epsilon = 1e-9);
    }

    /// Test repeated values against astropy reference
    ///
    /// Generated with:
    /// ```python
    /// from astropy.stats import bayesian_blocks
    /// import numpy as np
    /// i, j = np.triu_indices(30, 1)
    /// edges = bayesian_blocks(np.sort(j - i), fitness='events', p0=0.05)
    /// # Result: [1.0, 1.5, 13.5, 22.5, 29.0]
    /// ```
    #[test]
    fn test_astropy_repeated_values() {
        let t: Vec<f64> = (1..30)
            .flat_map(|dt| std::iter::repeat_n(dt as f64, 30 - dt))
            .collect();
        let edges = bayesian_blocks(&t, 0.05).unwrap();
        assert_eq!(edges.to_vec(), [1.0, 1.5, 13.5, 22.5, 29.0]);
    }

    #[test]
    fn test_neighboring_floats() {
        let mut t = vec![1.0_f64];
        for _ in 0..20 {
            t.push(t[t.len() - 1].next_up());
        }
        t.extend([2.0, 3.0, 4.0]);
        let edges = bayesian_blocks(&t, 0.05).unwrap();
        assert!(edges.windows(2).into_iter().all(|w| w[0] < w[1]));
    }

    fn total_fitness(edges: &[f64], n_before: &[usize], ncp_prior: f64, last: &[usize]) -> f64 {
        let mut end = last.len();
        let mut total = 0.0;
        while end > 0 {
            let start = last[end - 1];
            let n = (n_before[end] - n_before[start]) as f64;
            total += n * (n / (edges[end] - edges[start])).ln() - ncp_prior;
            end = start;
        }
        total
    }

    fn best_total_fitness(edges: &[f64], n_before: &[usize], ncp_prior: f64) -> f64 {
        let mut best = vec![0.0];
        for end in 1..edges.len() {
            let max = (0..end)
                .map(|start| {
                    let n = (n_before[end] - n_before[start]) as f64;
                    best[start] + n * (n / (edges[end] - edges[start])).ln() - ncp_prior
                })
                .fold(f64::NEG_INFINITY, f64::max);
            best.push(max);
        }
        best[best.len() - 1]
    }

    #[test]
    fn test_events_last_blocks_is_optimal() {
        let mut seed = 0_u64;
        let mut random = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1_u64 << 53) as f64
        };
        let check = |edges: &[f64], n_before: &[usize]| {
            for ncp_prior in [0.0, 0.5, 3.0, 10.0] {
                let last = events_last_blocks(edges, n_before, ncp_prior);
                let actual = total_fitness(edges, n_before, ncp_prior, &last);
                let desired = best_total_fitness(edges, n_before, ncp_prior);
                assert_abs_diff_eq!(actual, desired, epsilon = 1e-9 * (1.0 + desired.abs()));
            }
        };

        for i in 0..100 {
            let n_cells = 1 + 3 * i;
            let (mut edges, mut n_before) = (vec![0.0], vec![0]);
            let mut width = 1.0;
            for j in 0..n_cells {
                if random() < 0.05 {
                    width = (10.0 * random() - 5.0).exp();
                }
                edges.push(edges[j] + width * (0.01 - random().ln()));
                n_before.push(n_before[j] + 1 + (3.0 * random()) as usize);
            }
            check(&edges, &n_before);
        }

        let edges: Vec<_> = (0..=300).map(|i| 0.1 * i as f64).collect();
        let n_before: Vec<_> = (0..=300).collect();
        check(&edges, &n_before);
    }

    #[test]
    fn test_insufficient_data() {
        let empty: Vec<f64> = vec![];
        let result = bayesian_blocks(&empty, 0.05);
        assert!(matches!(
            result,
            Err(BayesianBlocksError::InsufficientData(2, 0))
        ));

        let single: Vec<f64> = vec![1.0];
        let result = bayesian_blocks(&single, 0.05);
        assert!(matches!(
            result,
            Err(BayesianBlocksError::InsufficientData(2, 1))
        ));
    }

    #[test]
    fn test_invalid_p0() {
        let t: Vec<f64> = (0..10).map(|i| i as f64).collect();

        let result = BayesianBlocks::new()
            .with_prior(Prior::P0(0.0))
            .find_bins(&t);
        assert!(matches!(result, Err(BayesianBlocksError::InvalidP0(_))));

        let result = BayesianBlocks::new()
            .with_prior(Prior::P0(1.0))
            .find_bins(&t);
        assert!(matches!(result, Err(BayesianBlocksError::InvalidP0(_))));

        let result = BayesianBlocks::new()
            .with_prior(Prior::P0(-0.1))
            .find_bins(&t);
        assert!(matches!(result, Err(BayesianBlocksError::InvalidP0(_))));
    }

    #[test]
    fn test_point_measures() {
        let t: Vec<f64> = (0..50).map(|i| i as f64).collect();
        let x: Vec<f64> = t.iter().map(|&ti| (ti * 0.1).sin()).collect();
        let sigma: Vec<f64> = vec![0.1; 50];

        let edges = bayesian_blocks_with_errors(&t, &x, &sigma, 0.05).unwrap();
        assert!(edges.len() >= 2);
    }

    /// Test point measurements against astropy reference
    ///
    /// Generated with:
    /// ```python
    /// from astropy.stats import bayesian_blocks
    /// import numpy as np
    /// t = np.arange(50.0)
    /// x = np.where(t < 25, 0.0, 0.1)
    /// edges = bayesian_blocks(t, x, 0.1, fitness='measures', p0=0.05)
    /// # Result: [0.0, 24.5, 49.0]
    /// x = np.sin(0.1 * t)
    /// sigma = 0.1 + 0.05 * (np.arange(50) % 4)
    /// edges = bayesian_blocks(t, x, sigma, fitness='measures', p0=0.05)
    /// # Result: [0.0, 2.5, 7.5, 24.5, 29.5, 34.5, 39.5, 49.0]
    /// ```
    #[test]
    fn test_astropy_point_measures() {
        let t: Vec<f64> = (0..50).map(|i| i as f64).collect();

        let x: Vec<f64> = (0..50).map(|i| if i < 25 { 0.0 } else { 0.1 }).collect();
        let edges = bayesian_blocks_with_errors(&t, &x, &[0.1; 50], 0.05).unwrap();
        assert_eq!(edges.to_vec(), [0.0, 24.5, 49.0]);

        let x: Vec<f64> = t.iter().map(|t| (0.1 * t).sin()).collect();
        let sigma: Vec<f64> = (0..50).map(|i| 0.1 + 0.05 * (i % 4) as f64).collect();
        let edges = bayesian_blocks_with_errors(&t, &x, &sigma, 0.05).unwrap();
        assert_eq!(
            edges.to_vec(),
            [0.0, 2.5, 7.5, 24.5, 29.5, 34.5, 39.5, 49.0]
        );
    }

    #[test]
    fn test_edges_sorted() {
        let t: Vec<f64> = (0..100).map(|i| i as f64 * 0.5).collect();
        let edges = bayesian_blocks(&t, 0.05).unwrap();

        for i in 1..edges.len() {
            assert!(edges[i] > edges[i - 1], "Edges must be strictly ascending");
        }
    }

    #[test]
    fn test_edges_contain_bounds() {
        let t: Vec<f64> = (0..100).map(|i| i as f64).collect();
        let edges = bayesian_blocks(&t, 0.05).unwrap();

        assert_abs_diff_eq!(edges[0], t[0], epsilon = 1e-10);
        assert_abs_diff_eq!(edges[edges.len() - 1], t[t.len() - 1], epsilon = 1e-10);
    }

    #[test]
    fn test_gamma_prior() {
        let t: Vec<f64> = (0..100).map(|i| i as f64).collect();

        // Lower gamma = stronger penalty = fewer blocks
        let edges_low_gamma = BayesianBlocks::new()
            .with_prior(Prior::Gamma(0.01))
            .find_bins(&t)
            .unwrap();

        // Higher gamma = weaker penalty = more blocks
        let edges_high_gamma = BayesianBlocks::new()
            .with_prior(Prior::Gamma(0.9))
            .find_bins(&t)
            .unwrap();

        assert!(edges_high_gamma.len() >= edges_low_gamma.len());
    }

    #[test]
    fn test_f32_support() {
        let t: Vec<f32> = (0..50).map(|i| i as f32).collect();
        let edges = bayesian_blocks(&t, 0.05).unwrap();
        assert!(edges.len() >= 2);
    }

    #[test]
    fn test_ncp_prior_direct() {
        let t: Vec<f64> = (0..50).map(|i| i as f64).collect();

        // Direct ncp_prior specification should work
        let edges = BayesianBlocks::new()
            .with_prior(Prior::NcpPrior(4.0))
            .find_bins(&t)
            .unwrap();
        assert!(edges.len() >= 2);
    }
}
