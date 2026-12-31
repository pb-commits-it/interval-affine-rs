#![forbid(unsafe_code)]

use std::env;
use std::hint::black_box;
use std::process;
use std::time::Instant;

use interval_affine_rs::{
    CalibrationChain, CalibrationStage, CondensedForm, Context, ContextN, Interval,
};

struct BenchSpec {
    name: &'static str,
    iters: u64,
    budget_ns_per_op: u64,
}

fn run_bench<F: FnMut() -> i64>(spec: &BenchSpec, check_budgets: bool, mut f: F) -> bool {
    // Warmup
    let mut sink: i64 = 0;
    for _ in 0..100 {
        sink = sink.wrapping_add(black_box(f()));
    }
    black_box(sink);

    let start = Instant::now();
    let mut acc: i64 = 0;
    for _ in 0..spec.iters {
        acc = acc.wrapping_add(black_box(f()));
    }
    let elapsed_ns = start.elapsed().as_nanos() as u64;
    black_box(acc);

    let ns_per_op = elapsed_ns / spec.iters.max(1);
    let status = if check_budgets && ns_per_op > spec.budget_ns_per_op {
        "OVER_BUDGET"
    } else {
        "OK"
    };
    println!(
        "{:<34} {:>8} iters  {:>6} ns/op  (budget {:>6} ns/op)  {}",
        spec.name, spec.iters, ns_per_op, spec.budget_ns_per_op, status
    );
    !(check_budgets && ns_per_op > spec.budget_ns_per_op)
}

fn main() {
    let mut quick = false;
    let mut check_budgets = false;
    for arg in env::args().skip(1) {
        match arg.as_str() {
            "--quick" => quick = true,
            "--check-budgets" => check_budgets = true,
            "--bench" => {}
            other => {
                eprintln!("unknown benchmark flag: {other}");
                process::exit(2);
            }
        }
    }

    let scale: u64 = if quick { 1_000 } else { 50_000 };
    let mut all_ok = true;

    // 1. Form::sub (8-slot)
    {
        let ctx = Context::new();
        let z = ctx.observe(1, 4).expect("z");
        let a = ctx.constant(105).expect("105").sub(&z).expect("a");
        let b = ctx.constant(101).expect("101").sub(&z).expect("b");
        let spec = BenchSpec {
            name: "Form::sub (8-slot)",
            iters: scale * 2,
            budget_ns_per_op: 2_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            black_box(a).sub(black_box(&b)).expect("sub").report().lo
        });
    }

    // 2. FormN::<32>::sub (32-slot)
    {
        let ctx = ContextN::<32>::new();
        let mut a = ctx.constant(100).expect("100");
        let mut b = ctx.constant(90).expect("90");
        for i in 0..16 {
            let s = ctx.observe(0, 2 + (i % 3)).expect("s");
            a = a.add(&s).expect("a+s");
            b = b.add(&s).expect("b+s");
        }
        let spec = BenchSpec {
            name: "FormN::<32>::sub (32-slot)",
            iters: scale * 2,
            budget_ns_per_op: 4_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            black_box(a).sub(black_box(&b)).expect("sub32").report().lo
        });
    }

    // 3. ContextN::<8>::linear_comb
    {
        let ctx = Context::new();
        let f0 = ctx.observe(1, 5).expect("f0");
        let f1 = ctx.observe(-3, 7).expect("f1");
        let f2 = ctx.observe(10, 14).expect("f2");
        let f3 = ctx.observe(-8, -2).expect("f3");
        let terms = [(f0, 3), (f1, -2), (f2, 5), (f3, -4)];
        let spec = BenchSpec {
            name: "ContextN::<8>::linear_comb",
            iters: scale,
            budget_ns_per_op: 5_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            ctx.linear_comb(black_box(&terms))
                .expect("linear_comb")
                .report()
                .hi
        });
    }

    // 4. FormN::<16>::mul
    {
        let spec = BenchSpec {
            name: "FormN::<16>::mul",
            iters: scale,
            budget_ns_per_op: 10_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            let ctx = ContextN::<16>::new();
            let x = ctx.observe(10, 14).expect("x");
            let y = ctx.observe(20, 25).expect("y");
            black_box(x).mul(black_box(&y)).expect("mul").report().hi
        });
    }

    // 5. FormN::<16>::square
    {
        let spec = BenchSpec {
            name: "FormN::<16>::square",
            iters: scale,
            budget_ns_per_op: 10_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            let ctx = ContextN::<16>::new();
            let x = ctx.observe(10, 14).expect("x");
            black_box(x).square().expect("square").report().hi
        });
    }

    // 6. CondensedForm::<8>::mul
    {
        let ctx = Context::new();
        let x: CondensedForm<'_, 8> = ctx.observe(10, 14).expect("x").into_condensed();
        let y: CondensedForm<'_, 8> = ctx.observe(20, 25).expect("y").into_condensed();
        let spec = BenchSpec {
            name: "CondensedForm::<8>::mul",
            iters: scale * 2,
            budget_ns_per_op: 5_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            black_box(x).mul(black_box(&y)).expect("cmul").report().hi
        });
    }

    // 7. FormN::<16>::scaled_affine_div
    {
        let spec = BenchSpec {
            name: "FormN::<16>::scaled_affine_div",
            iters: scale,
            budget_ns_per_op: 15_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            let ctx = ContextN::<16>::new();
            let x = ctx.observe(100, 104).expect("x");
            black_box(x)
                .scaled_affine_div(black_box(&x), 1000)
                .expect("div")
                .report()
                .hi
        });
    }

    // 8. CalibrationChain::<4>::apply_fused
    {
        let chain = CalibrationChain::<4>::try_from_slice(&[
            CalibrationStage::OffsetTicks(-120),
            CalibrationStage::GainRational {
                num: 3300,
                den: 4096,
            },
            CalibrationStage::GainRational {
                num: 1003,
                den: 1000,
            },
            CalibrationStage::AffineTransfer {
                gain_num: 10,
                gain_den: 100,
                offset_ticks: -50,
            },
        ])
        .expect("chain");
        let spec = BenchSpec {
            name: "CalibrationChain::<4>::apply_fused",
            iters: scale,
            budget_ns_per_op: 15_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            let ctx = Context::new();
            let adc = ctx.observe(2040, 2060).expect("adc");
            chain
                .apply_fused(black_box(adc))
                .expect("fused")
                .report()
                .hi
        });
    }

    // 9. FormN::<8>::check_within
    {
        let ctx = Context::new();
        let x = ctx.observe(10, 20).expect("x");
        let target = Interval::new(5, 25).expect("5..25");
        let spec = BenchSpec {
            name: "FormN::<8>::check_within",
            iters: scale * 2,
            budget_ns_per_op: 2_000,
        };
        all_ok &= run_bench(&spec, check_budgets, || {
            black_box(x)
                .check_within(black_box(target))
                .worst_case_margin
        });
    }

    if !all_ok {
        eprintln!("FAIL: one or more benchmarks exceeded --check-budgets ceiling");
        process::exit(1);
    }
}
