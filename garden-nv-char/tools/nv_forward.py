"""NV 磁成像的正向模型与可测性评估（G4）。

(1) 毕奥-萨伐尔有限宽导线正向模型：给定线宽 w、扫描高度 d、电流 I，
    输出 B_z(x) 剖面与「可分辨电流密度-距离相图」（信噪比阈值 s指定时）。
(2) 双峰解耦：f_±(r) = D(T(r)) ± γ_NV·B_NV(r)
    ⇒ B_NV(r) = [f_+(r) − f_−(r)] / (2γ_NV)
       ΔT(r) = [f_+(r) + f_−(r) − 2·D0] / (2·dD/dT)，dD/dT ≈ −74 kHz/K。
    输入双峰频率 CSV（列：x,f_plus,f_minus），输出纯磁场与纯温升剖面。

不伪造数据：无输入文件时仅打印公式与相图参数说明。
"""
import argparse
import csv
import json
import math

MU0 = 4e-7 * math.pi  # T·m/A
GAMMA_NV = 2.8e6 * 2 * math.pi  # rad/s/T (γ_e ≈ 28 GHz/T)
DDDT = -74e3  # Hz/K，NV 零场劈裂温度系数


def bz_finite_strip(x, w, d, I):
    """宽 2w 的无限长导体带在高度 d 处的 B_z（对称面 x=0）。解析式。"""
    a = (x + w) / d
    b = (x - w) / d

    def f(t):
        return t / (1 + t * t)  # d/dt of atan? 见教科书：B_z = μ0 I/(4πw)·[f(a)-f(b)]

    return MU0 * I / (4 * math.pi * w) * (a / (1 + a * a) - b / (1 + b * b))


def phase_diagram(w, d, snr_threshold=5.0, sensor_noise=2e-9, points=24):
    """最小可分辨电流 I_min(d) = snr·noise / max|B_z/I|。"""
    rows = []
    for dd in [d * k for k in (1, 2, 3, 4, 5, 8, 10, 15, 20)]:
        bb = max(abs(bz_finite_strip(x, w, dd, 1e-3)) for x in
                 [ -w + i * (4 * w) / 200 for i in range(201)])  # T per 1 mA
        sens = bb / 1e-3  # T/A
        i_min = snr_threshold * sensor_noise / sens if sens else float("inf")
        rows.append({"height_m": dd, "min_current_A": round(i_min, 9)})
    return rows


def dual_peak(csv_path, d0_hz=2.87e9):
    out = []
    for r in csv.DictReader(open(csv_path, encoding="utf-8-sig")):
        fp, fm = float(r["f_plus"]), float(r["f_minus"])
        b = (fp - fm) / (2 * GAMMA_NV)
        dt = ((fp + fm) - 2 * d0_hz) / (2 * DDDT)
        out.append({"x": r.get("x", ""), "B_NV_T": b, "dT_K": dt})
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--wire-width", type=float, default=2e-6)
    ap.add_argument("--height", type=float, default=100e-9)
    ap.add_argument("--dual-csv")
    a = ap.parse_args()
    res = {"phase_diagram_I_min": phase_diagram(a.wire_width, a.height),
           "formulas": {"B_NV": "(f+ - f-)/(2*gamma_NV)", "dT": "(f+ + f- - 2*D0)/(2*dD/dT)",
                        "dD/dT(K)": DDDT}}
    if a.dual_csv:
        res["decoupled"] = dual_peak(a.dual_csv)
    print(json.dumps(res, ensure_ascii=False, indent=1))
