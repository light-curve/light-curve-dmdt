use conv::*;
use criterion::Criterion;
use light_curve_dmdt::{DmDt, Float, Grid, GridTrait, LinearGrid};
use ndarray::Array1;
use std::hint::black_box;

pub fn bench_linear_grid_idx(c: &mut Criterion) {
    let values = [-0.1_f32, 0.0, 0.5, 0.9, 1.0, 1.1];

    let linear_grid = LinearGrid::new(0.0_f32, 1.0, 33);
    let linear_grid_enum = Grid::Linear(linear_grid.clone());

    c.bench_function("LinearGrid::idx", |b| {
        b.iter(|| {
            for &x in values.iter() {
                black_box(black_box(&linear_grid).idx(black_box(x)));
            }
        })
    });
    c.bench_function("wrapped LinearGrid::idx", |b| {
        b.iter(|| {
            for &x in values.iter() {
                black_box(black_box(&linear_grid_enum).idx(black_box(x)));
            }
        })
    });
}

pub fn bench_log_linear_grids<T>(c: &mut Criterion)
where
    T: Float + ValueFrom<f32>,
{
    let dmdt_lg_linear = DmDt::from_lgdt_dm_limits(
        T::zero(),
        2.0_f32.value_as::<T>().unwrap(),
        32,
        1.25_f32.value_as::<T>().unwrap(),
        32,
    );
    let dmdt_arrays: DmDt<T> = DmDt {
        dt_grid: Grid::array(Array1::logspace(
            10.0_f32.value_as::<T>().unwrap(),
            0.0_f32.value_as::<T>().unwrap(),
            2.0_f32.value_as::<T>().unwrap(),
            33,
        ))
        .unwrap(),
        dm_grid: Grid::array(Array1::linspace(
            -(1.25_f32.value_as::<T>().unwrap()),
            1.25_f32.value_as::<T>().unwrap(),
            33,
        ))
        .unwrap(),
    };

    let t = Array1::linspace(T::zero(), 100.0_f32.value_as::<T>().unwrap(), 101);
    let m = t.mapv(T::sin);

    c.bench_function(
        format!(
            "DmDt<{}>::points, log and linear grids",
            std::any::type_name::<T>()
        )
        .as_str(),
        |b| {
            b.iter(|| {
                black_box(
                    dmdt_lg_linear.points(black_box(t.as_slice().unwrap()), m.as_slice().unwrap()),
                );
            })
        },
    );

    c.bench_function(
        format!("DmDt<{}>::points, array grids", std::any::type_name::<T>()).as_str(),
        |b| {
            b.iter(|| {
                black_box(
                    dmdt_arrays.points(black_box(t.as_slice().unwrap()), m.as_slice().unwrap()),
                );
            })
        },
    );

    for (name, dmdt) in [
        ("log dt grid", &dmdt_lg_linear),
        ("array dt grid", &dmdt_arrays),
    ] {
        c.bench_function(
            format!("DmDt<{}>::dt_points, {}", std::any::type_name::<T>(), name).as_str(),
            |b| {
                b.iter(|| {
                    black_box(dmdt.dt_points(black_box(t.as_slice().unwrap())));
                })
            },
        );
    }
}

pub fn bench_points_n_obs(c: &mut Criterion) {
    let dmdt = DmDt::from_lgdt_dm_limits(0.0_f32, 2.0, 32, 1.25, 32);

    for n_obs in [100, 300, 1000, 3000] {
        for (name, step) in [("fixed span", 100.0 / n_obs as f64), ("fixed cadence", 1.0)] {
            let t: Vec<f32> = (0..n_obs)
                .map(|i| (step * (i as f64 + 0.45 * f64::sin((i * i) as f64))) as f32)
                .collect();
            let m: Vec<f32> = t.iter().map(|x| x.sin()).collect();

            c.bench_function(format!("points, {name}, n_obs = {n_obs}").as_str(), |b| {
                b.iter(|| black_box(dmdt.points(black_box(&t), black_box(&m))))
            });
            c.bench_function(
                format!("dt_points, {name}, n_obs = {n_obs}").as_str(),
                |b| b.iter(|| black_box(dmdt.dt_points(black_box(&t)))),
            );
        }
    }
}
