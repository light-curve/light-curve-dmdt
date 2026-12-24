use crate::{
    ArrayGridError, BayesianBlocksError, CellIndex, ErfFloat, ErrorFunction, Float, Grid,
    GridTrait, LgGrid, LinearGrid, bayesian_blocks,
};

use ndarray::{Array1, Array2};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};
use std::fmt::Debug;
use thiserror::Error;

/// Error type for automatic grid creation
#[derive(Error, Debug)]
pub enum DmDtAutoGridError {
    #[error("insufficient dt values, need at least 2 unique time differences")]
    InsufficientDtValues,
    #[error("insufficient dm values, need at least 2 unique magnitude differences")]
    InsufficientDmValues,
    #[error("Bayesian blocks error: {0}")]
    BayesianBlocks(#[from] BayesianBlocksError),
    #[error("grid construction error: {0}")]
    GridError(#[from] ArrayGridError),
}

/// dm–dt map plotter
#[derive(Clone, Debug)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct DmDt<T>
where
    T: Float,
{
    pub dt_grid: Grid<T>,
    pub dm_grid: Grid<T>,
}

impl<T> DmDt<T>
where
    T: Float,
{
    /// Create new [DmDt]
    pub fn from_grids<Gdt, Gdm>(dt_grid: Gdt, dm_grid: Gdm) -> Self
    where
        Gdt: Into<Grid<T>>,
        Gdm: Into<Grid<T>>,
    {
        Self {
            dt_grid: dt_grid.into(),
            dm_grid: dm_grid.into(),
        }
    }

    /// Create new [DmDt] with logarithmic dt grid and linear dm grid
    ///
    /// dt grid will have borders `[10^min_lgdt, 10^max_lgdt)`, dm grid will have borders
    /// `[-max_abs_dm, max_abs_dm)`
    pub fn from_lgdt_dm_limits(
        min_lgdt: T,
        max_lgdt: T,
        lgdt_size: usize,
        max_abs_dm: T,
        dm_size: usize,
    ) -> Self {
        Self::from_grids(
            LgGrid::from_lg_start_end(min_lgdt, max_lgdt, lgdt_size),
            LinearGrid::new(-max_abs_dm, max_abs_dm, dm_size),
        )
    }

    /// Create new [DmDt] with dt grid boundaries determined by Bayesian blocks
    ///
    /// This method uses the Bayesian blocks algorithm (Scargle et al. 2013) to automatically
    /// determine optimal bin edges for the dt axis based on the distribution of time differences
    /// in the input data. The dm grid uses uniform linear spacing.
    ///
    /// # Arguments
    /// * `t` - Sorted time values to analyze for dt grid boundaries
    /// * `max_abs_dm` - Maximum absolute dm value for the symmetric dm grid
    /// * `dm_size` - Number of cells in the dm grid
    /// * `p0` - False alarm probability for Bayesian blocks (typical: 0.05)
    ///
    /// # Returns
    /// A new [DmDt] instance, or an error if Bayesian blocks computation fails
    ///
    /// # Example
    /// ```
    /// use light_curve_dmdt::DmDt;
    ///
    /// let times: Vec<f64> = (0..100).map(|i| i as f64).collect();
    /// let dmdt = DmDt::from_auto_dt_linear_dm(&times, 3.0, 32, 0.05).unwrap();
    /// ```
    pub fn from_auto_dt_linear_dm(
        t: &[T],
        max_abs_dm: T,
        dm_size: usize,
        p0: f64,
    ) -> Result<Self, DmDtAutoGridError> {
        let dt_values = Self::sorted_dt(t);

        if dt_values.len() < 2 {
            return Err(DmDtAutoGridError::InsufficientDtValues);
        }

        let dt_edges = bayesian_blocks(&dt_values, p0)?;
        let dt_grid = Grid::array(dt_edges)?;
        let dm_grid = LinearGrid::new(-max_abs_dm, max_abs_dm, dm_size);

        Ok(Self::from_grids(dt_grid, dm_grid))
    }

    /// Create new [DmDt] with both dt and dm grid boundaries determined by Bayesian blocks
    ///
    /// This method uses the Bayesian blocks algorithm for both axes:
    /// - dt axis: based on distribution of time differences
    /// - dm axis: based on distribution of magnitude differences
    ///
    /// # Arguments
    /// * `t` - Sorted time values
    /// * `m` - Magnitude values corresponding to times
    /// * `p0` - False alarm probability for Bayesian blocks (typical: 0.05)
    ///
    /// # Returns
    /// A new [DmDt] instance, or an error if computation fails
    pub fn from_auto_grids(t: &[T], m: &[T], p0: f64) -> Result<Self, DmDtAutoGridError> {
        let dt_values = Self::sorted_dt(t);
        let dm_values = Self::sorted_dm(m);

        if dt_values.len() < 2 {
            return Err(DmDtAutoGridError::InsufficientDtValues);
        }
        if dm_values.len() < 2 {
            return Err(DmDtAutoGridError::InsufficientDmValues);
        }

        let dt_edges = bayesian_blocks(&dt_values, p0)?;
        let dm_edges = bayesian_blocks(&dm_values, p0)?;

        let dt_grid = Grid::array(dt_edges)?;
        let dm_grid = Grid::array(dm_edges)?;

        Ok(Self::from_grids(dt_grid, dm_grid))
    }

    /// Compute all pairwise time differences, sorted in ascending order
    fn sorted_dt(t: &[T]) -> Vec<T> {
        let n = t.len();
        if n < 2 {
            return Vec::new();
        }

        let mut dt_values: Vec<T> = (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .map(|(i, j)| t[j] - t[i])
            .collect();
        dt_values.sort_by(|a, b| a.partial_cmp(b).unwrap());
        dt_values
    }

    /// Compute all pairwise magnitude differences, sorted in ascending order
    fn sorted_dm(m: &[T]) -> Vec<T> {
        let n = m.len();
        if n < 2 {
            return Vec::new();
        }

        let mut dm_values: Vec<T> = (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .map(|(i, j)| m[j] - m[i])
            .collect();
        dm_values.sort_by(|a, b| a.partial_cmp(b).unwrap());
        dm_values
    }

    /// N dt by N dm
    pub fn shape(&self) -> (usize, usize) {
        (self.dt_grid.cell_count(), self.dm_grid.cell_count())
    }

    /// Represents each pair of (t, m) points as a unity value in dm-dt map
    ///
    /// `t` must be an ascending slice
    pub fn points(&self, t: &[T], m: &[T]) -> Array2<u64> {
        let mut a = Array2::zeros(self.shape());
        let borders = self.dt_grid.get_borders();
        let borders = borders.as_slice().unwrap();
        for (i1, (&x1, &y1)) in t.iter().zip(m.iter()).enumerate() {
            let mut n_passed = 0;
            for (&x2, &y2) in t[i1 + 1..].iter().zip(m[i1 + 1..].iter()) {
                let dt = x2 - x1;
                while n_passed < borders.len() && borders[n_passed] <= dt {
                    n_passed += 1;
                }
                if n_passed == 0 {
                    continue;
                }
                if n_passed == borders.len() {
                    break;
                }
                let idx_dt = n_passed - 1;
                let dm = y2 - y1;
                let idx_dm = match self.dm_grid.idx(dm) {
                    CellIndex::Value(idx_dm) => idx_dm,
                    CellIndex::LowerMin | CellIndex::GreaterMax => continue,
                };
                a[(idx_dt, idx_dm)] += 1;
            }
        }
        a
    }

    #[cfg_attr(feature = "fast-math", reassoc::algebraic)]
    fn update_gausses_helper<Erf>(
        &self,
        a: &mut Array2<T>,
        idx_dt: usize,
        y1: T,
        y2: T,
        d1: T,
        d2: T,
    ) where
        T: ErfFloat,
        Erf: ErrorFunction<T>,
    {
        let dm = y2 - y1;
        let dm_err = T::sqrt(d1 + d2);

        let min_idx_dm = match self
            .dm_grid
            .idx(dm + Erf::min_dx_nonzero_normal_cdf(dm_err))
        {
            CellIndex::LowerMin => 0,
            CellIndex::GreaterMax => return,
            CellIndex::Value(min_idx_dm) => min_idx_dm,
        };
        let max_idx_dm = match self
            .dm_grid
            .idx(dm + Erf::max_dx_nonunity_normal_cdf(dm_err))
        {
            CellIndex::LowerMin => return,
            CellIndex::GreaterMax => self.dm_grid.cell_count(),
            CellIndex::Value(i) => usize::min(i + 1, self.dm_grid.cell_count()),
        };

        let inv_sqrt2_dm_err = T::FRAC_1_SQRT_2() / dm_err;

        let borders = self.dm_grid.get_borders();
        let borders = &borders.as_slice().unwrap()[min_idx_dm..max_idx_dm + 1];
        let mut row = a.row_mut(idx_dt);
        let cells = &mut row.as_slice_mut().unwrap()[min_idx_dm..max_idx_dm];
        let mut left = Erf::erf((borders[0] - dm) * inv_sqrt2_dm_err);
        for (cell, &border) in cells.iter_mut().zip(&borders[1..]) {
            let right = Erf::erf((border - dm) * inv_sqrt2_dm_err);
            *cell += T::half() * (right - left);
            left = right;
        }
    }

    /// Represents each pair of (t, m, err2) points as a Gaussian distribution in dm-dt map
    ///
    /// `t` must be an ascending slice.
    ///
    /// Each observation is assumed to happen at time moment `t_i` and have Gaussian distribution of
    /// its magnitude `N(m_i, err2_i)`. Each pair of observations
    /// `(t_1, m_1, err2_1), (t_2, m_2, err2_2)` is represented by 1-D Gaussian in the dm-dt space
    /// having constant `dt` and `dm ~ N(m2-m1, err2_1 + err2_2)`. This distribution is integrated
    /// over each cell using `Erf` struct implementing [ErrorFunction].
    pub fn gausses<Erf>(&self, t: &[T], m: &[T], err2: &[T]) -> Array2<T>
    where
        T: ErfFloat,
        Erf: ErrorFunction<T>,
    {
        let mut a = Array2::zeros(self.shape());
        for (i1, ((&x1, &y1), &d1)) in t.iter().zip(m.iter()).zip(err2.iter()).enumerate() {
            for ((&x2, &y2), &d2) in t[i1 + 1..]
                .iter()
                .zip(m[i1 + 1..].iter())
                .zip(err2[i1 + 1..].iter())
            {
                let dt = x2 - x1;
                let idx_dt = match self.dt_grid.idx(dt) {
                    CellIndex::LowerMin => continue,
                    CellIndex::GreaterMax => break,
                    CellIndex::Value(idx_dt) => idx_dt,
                };
                self.update_gausses_helper::<Erf>(&mut a, idx_dt, y1, y2, d1, d2);
            }
        }
        a
    }

    /// Count dt in the each dt grid cell
    pub fn dt_points(&self, t: &[T]) -> Array1<u64> {
        let mut a = Array1::zeros(self.dt_grid.cell_count());
        let borders = self.dt_grid.get_borders();
        let borders = borders.as_slice().unwrap();
        for (i1, &x1) in t.iter().enumerate() {
            let mut n_passed = 0;
            for &x2 in t[i1 + 1..].iter() {
                let dt = x2 - x1;
                while n_passed < borders.len() && borders[n_passed] <= dt {
                    n_passed += 1;
                }
                if n_passed == 0 {
                    continue;
                }
                if n_passed == borders.len() {
                    break;
                }
                let idx_dt = n_passed - 1;
                a[idx_dt] += 1;
            }
        }
        a
    }

    /// Conditional probability `p(m2-m1|t2-t1)`
    ///
    /// Technically it is optimized version of [DmDt::gausses()] normalized by [DmDt::dt_points] but
    /// with better performance. Mathematically it represents the distribution of conditional
    /// probability `p(m2-m1|t2-t1)`, see
    /// [Soraisam et al. 2020](https://doi.org/10.3847/1538-4357/ab7b61) for details.
    pub fn cond_prob<Erf>(&self, t: &[T], m: &[T], err2: &[T]) -> Array2<T>
    where
        T: ErfFloat,
        Erf: ErrorFunction<T>,
    {
        let mut a: Array2<T> = Array2::zeros(self.shape());
        let mut dt_points: Array1<u64> = Array1::zeros(self.dt_grid.cell_count());
        for (i1, ((&x1, &y1), &d1)) in t.iter().zip(m.iter()).zip(err2.iter()).enumerate() {
            for ((&x2, &y2), &d2) in t[i1 + 1..]
                .iter()
                .zip(m[i1 + 1..].iter())
                .zip(err2[i1 + 1..].iter())
            {
                let dt = x2 - x1;
                let idx_dt = match self.dt_grid.idx(dt) {
                    CellIndex::LowerMin => continue,
                    CellIndex::GreaterMax => break,
                    CellIndex::Value(idx_dt) => idx_dt,
                };

                dt_points[idx_dt] += 1;

                self.update_gausses_helper::<Erf>(&mut a, idx_dt, y1, y2, d1, d2);
            }
        }
        ndarray::Zip::from(a.rows_mut())
            .and(&dt_points)
            .for_each(|mut row, &count| {
                if count == 0 {
                    return;
                }
                row /= T::approx_from(count).unwrap();
            });
        a
    }
}

#[cfg(test)]
mod test {
    use super::*;

    use crate::dmdt::DmDt;
    use crate::erf::{Eps1Over1e3Erf, ExactErf};

    use approx::assert_abs_diff_eq;
    use ndarray::Axis;
    use static_assertions::assert_impl_all;

    assert_impl_all!(DmDt<f32>: Clone, Debug, Send, Sync);
    #[cfg(feature = "serde")]
    assert_impl_all!(DmDt<f32>: Serialize, Deserialize<'static>);
    assert_impl_all!(DmDt<f64>: Clone, Debug, Send, Sync);
    #[cfg(feature = "serde")]
    assert_impl_all!(DmDt<f64>: Serialize, Deserialize<'static>);

    #[test]
    fn dt_points_vs_grid_idx() {
        let t: Vec<f64> = (0..200).map(|i| 0.5 * i as f64).collect();
        let grids = [
            Grid::log_from_lg_start_end(0.0, 1.5, 16),
            Grid::linear(1.0, 50.0, 49),
            Grid::array(Array1::from(vec![0.0, 0.5, 3.0, 20.0])).unwrap(),
        ];
        for dt_grid in grids {
            let mut desired = Array1::<u64>::zeros(dt_grid.cell_count());
            for (i, t1) in t.iter().enumerate() {
                for t2 in &t[i + 1..] {
                    if let CellIndex::Value(idx) = dt_grid.idx(t2 - t1) {
                        desired[idx] += 1;
                    }
                }
            }
            let dmdt = DmDt::from_grids(dt_grid, LinearGrid::new(-1.0, 1.0, 2));
            assert_eq!(dmdt.dt_points(&t), desired);
            assert_eq!(
                dmdt.points(&t, &vec![0.0; t.len()]).sum_axis(Axis(1)),
                desired
            );
        }
    }

    #[test]
    fn dt_points_vs_points() {
        let dmdt = DmDt::from_lgdt_dm_limits(0.0_f32, 2.0_f32, 32, 3.0_f32, 32);
        let t = Array1::linspace(0.0, 100.0, 101);
        // dm is within map borders
        let m = t.mapv(f32::sin);

        let points = dmdt.points(t.as_slice().unwrap(), m.as_slice().unwrap());
        let dt_points = dmdt.dt_points(t.as_slice().unwrap());

        assert_eq!(points.sum_axis(Axis(1)), dt_points,);
    }

    #[test]
    fn dt_points_vs_gausses() {
        let dmdt = DmDt::from_lgdt_dm_limits(0.0_f32, 2.0_f32, 32, 3.0_f32, 32);
        let t = Array1::linspace(0.0, 100.0, 101);
        // dm is within map borders
        let m = t.mapv(f32::sin);
        // err is ~0.03
        let err2 = Array1::from_elem(101, 0.001_f32);

        let gausses = dmdt.gausses::<ExactErf>(
            t.as_slice().unwrap(),
            m.as_slice().unwrap(),
            err2.as_slice().unwrap(),
        );
        let sum_gausses = gausses.sum_axis(Axis(1));
        let dt_points = dmdt.dt_points(t.as_slice().unwrap()).mapv(|x| x as f32);

        assert_abs_diff_eq!(
            sum_gausses.as_slice().unwrap(),
            dt_points.as_slice().unwrap(),
            epsilon = 1e-4,
        );
    }

    #[test]
    fn cond_prob() {
        let dmdt = DmDt::from_lgdt_dm_limits(0.0_f32, 2.0_f32, 32, 1.25_f32, 32);

        let t = Array1::linspace(0.0, 100.0, 101);
        let m = t.mapv(f32::sin);
        // err is ~0.03
        let err2 = Array1::from_elem(101, 0.001);

        let from_gausses_dt_points = {
            let mut map = dmdt.gausses::<Eps1Over1e3Erf>(
                t.as_slice().unwrap(),
                m.as_slice().unwrap(),
                err2.as_slice_memory_order().unwrap(),
            );
            let dt_points = dmdt.dt_points(t.as_slice().unwrap());
            let dt_non_zero_points = dt_points.mapv(|x| if x == 0 { 1.0 } else { x as f32 });
            map /= &dt_non_zero_points.to_shape((map.nrows(), 1)).unwrap();
            map
        };

        let from_cond_prob = dmdt.cond_prob::<Eps1Over1e3Erf>(
            t.as_slice().unwrap(),
            m.as_slice().unwrap(),
            err2.as_slice().unwrap(),
        );

        assert_abs_diff_eq!(
            from_gausses_dt_points.as_slice().unwrap(),
            from_cond_prob.as_slice().unwrap(),
            epsilon = f32::EPSILON,
        );
    }
}
