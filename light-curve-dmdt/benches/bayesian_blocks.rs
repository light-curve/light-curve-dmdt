use criterion::{BenchmarkId, Criterion};
use light_curve_dmdt::{DmDt, bayesian_blocks, bayesian_blocks_with_errors};
use std::hint::black_box;

fn pseudo_random(i: usize) -> f64 {
    ((i * i) as f64 * std::f64::consts::SQRT_2).fract()
}

fn light_curve(n_obs: usize) -> (Vec<f64>, Vec<f64>) {
    let mut t: Vec<_> = (1..=n_obs).map(|i| 1000.0 * pseudo_random(i)).collect();
    t.sort_by(f64::total_cmp);
    let m = t
        .iter()
        .enumerate()
        .map(|(i, t)| t.sin() + 0.1 * pseudo_random(n_obs + i + 1))
        .collect();
    (t, m)
}

pub fn bench_bayesian_blocks(c: &mut Criterion) {
    let mut group = c.benchmark_group("Bayesian blocks");
    group.sample_size(10);

    for n_obs in [30, 100, 300] {
        let (t, m) = light_curve(n_obs);

        let mut dt: Vec<_> = (0..n_obs)
            .flat_map(|i| (i + 1..n_obs).map(move |j| (i, j)))
            .map(|(i, j)| t[j] - t[i])
            .collect();
        dt.sort_by(f64::total_cmp);
        group.bench_function(BenchmarkId::new("bayesian_blocks(dt)", n_obs), |b| {
            b.iter(|| bayesian_blocks(black_box(&dt), 0.05).unwrap())
        });

        group.bench_function(BenchmarkId::new("DmDt::from_auto_grids", n_obs), |b| {
            b.iter(|| DmDt::from_auto_grids(black_box(&t), black_box(&m), 0.05).unwrap())
        });
    }

    for n_obs in [100, 1000, 3000] {
        let (t, m) = light_curve(n_obs);
        let sigma = vec![0.1; n_obs];
        group.bench_function(
            BenchmarkId::new("bayesian_blocks_with_errors", n_obs),
            |b| {
                b.iter(|| {
                    bayesian_blocks_with_errors(black_box(&t), black_box(&m), &sigma, 0.05).unwrap()
                })
            },
        );
    }
    group.finish();
}
