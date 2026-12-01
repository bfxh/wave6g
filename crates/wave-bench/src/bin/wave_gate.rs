//! `wave-gate`：拿两版 `wave-bench` 输出做逐列对比。
//!
//! 只比较“可复算”的列：凡是带时间/吞吐单位的列（`*_us`、`*_mbps`、
//! `speedup`、`*_ns`）一律跳过，因为同一台机器跑两次都会差几个百分点。
//! 判定：值 ≤ 1 的列允许绝对误差 0.05，其余列允许相对误差 5%。
//! 阈值不能更紧：跨机器 glibc 的 `ln/cos` 末位差异会改变个别噪声样本，
//! 瀑布区一两个帧的 BLER 波动就会被 2% 误判成回归。

use std::collections::BTreeMap;
use std::process::ExitCode;

type Row = (String, BTreeMap<String, String>);

fn parse(path: &str) -> Result<Vec<Row>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("读 {path} 失败: {e}"))?;
    let mut rows = Vec::new();
    for (line_no, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut fields = line.split(',');
        let name = fields.next().unwrap_or_default().to_string();
        let mut map = BTreeMap::new();
        for (pos, field) in fields.enumerate() {
            let (k, v) = match field.split_once('=') {
                Some((k, v)) => (k.trim().to_string(), v.trim().to_string()),
                // `ldpc,encode,...` 这类行有位置量，按列号当键，仍然参与比较。
                None => (format!("#{pos}"), field.trim().to_string()),
            };
            map.insert(k, v);
        }
        let _ = line_no;
        rows.push((name, map));
    }
    Ok(rows)
}

fn is_timing(key: &str) -> bool {
    const MARKERS: [&str; 12] = [
        "_us", "_mbps", "_kbps", "_nbps", "_per_s", "_per_cw", "_per_batch", "speedup", "_ns",
        "_seconds", "_ms", "_trial",
    ];
    matches!(key, "mbps" | "kbps" | "nbps" | "us" | "ns" | "ms")
        || MARKERS.iter().any(|m| key.contains(m))
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("用法: wave-gate <baseline.csv> <candidate.csv> [--tol 0.05]");
        return ExitCode::from(2);
    }
    let mut tol = 0.05f64;
    if let Some(pos) = args.iter().position(|a| a == "--tol")
        && let Some(v) = args.get(pos + 1).and_then(|v| v.parse().ok()) {
            tol = v;
        }
    let baseline = match parse(&args[0]) {
        Ok(rows) => rows,
        Err(e) => {
            eprintln!("{e}");
            return ExitCode::from(2);
        }
    };
    let candidate = match parse(&args[1]) {
        Ok(rows) => rows,
        Err(e) => {
            eprintln!("{e}");
            return ExitCode::from(2);
        }
    };
    if baseline.len() != candidate.len() {
        eprintln!(
            "行数不同: baseline={} candidate={}",
            baseline.len(),
            candidate.len()
        );
        return ExitCode::FAILURE;
    }
    let mut mismatches = 0usize;
    let mut compared = 0usize;
    for (idx, ((name_b, cols_b), (name_c, cols_c))) in baseline.iter().zip(&candidate).enumerate() {
        if name_b != name_c || cols_b.keys().ne(cols_c.keys()) {
            eprintln!("第 {idx} 行列结构不同: {name_b} vs {name_c}");
            mismatches += 1;
            continue;
        }
        for (key, vb) in cols_b {
            if is_timing(key) {
                continue;
            }
            let vc = &cols_c[key];
            compared += 1;
            let (Ok(fb), Ok(fc)) = (vb.parse::<f64>(), vc.parse::<f64>()) else {
                if vb != vc {
                    eprintln!("第 {idx} 行 {name_b}.{key}: `{vb}` vs `{vc}`");
                    mismatches += 1;
                }
                continue;
            };
            if fb.is_nan() && fc.is_nan() {
                continue; // 同一位置都是 NaN，视为一致（不做数值比较）。
            }
            let diff = (fb - fc).abs();
            let ok = if fb.abs() <= 1.0 {
                diff <= tol
            } else {
                diff <= tol * fb.abs().max(fc.abs())
            };
            if !ok {
                eprintln!("第 {idx} 行 {name_b}.{key}: {vb} vs {vc} (diff={diff:.4})");
                mismatches += 1;
            }
        }
    }
    println!(
        "wave_gate,rows={},values={},tol={tol},mismatches={mismatches}",
        baseline.len(),
        compared
    );
    if mismatches == 0 {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}
