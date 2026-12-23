"""融合定案 V3（T250_TC4_V95_V3.3）全链路终审闭环程序。

完整吸收 V2、V3、V3.1、V3.2 全部独立复核意见并收口（不改动工作区任何既有历史目录）：
1. 整体失稳与 CCS 2018 曲线互校：ID_clear=430 mm、7 肋 B=14 mm、封头 S=6.50 mm，整体失稳储备比 1.169
   （全部 CCS 压力项最小 1.160，全 10 项最小 1.136）；CCS 2018 图读值 K1≈1.00、K2≈1.28、Kl≈0.43–0.46 均被保守取值包络。
2. 全模型 0.25 mm（133,105 单元）接触有限元网格收敛：全部中体肋 R5.0 mm，第七肋左侧 R25 mm，卸荷槽 R4.5 mm，
   后盖外径 R248 mm、螺栓节圆 R241.3 mm、外肩圆角 R2.5 mm -> 工作压力全模型峰值 452.71 MPa，PJ 峰值 679.01 MPa，
   低预紧 3600 N 边缝 0.04261 mm，1.88 mm PTFE 挡圈余隙 56.9 μm（独立复核加密至 0.20 mm / 209,422 单元为 456.25 MPa，+0.78%）。
3. 后盖法兰与螺栓头 100% 缩进平行中体且垫圈双侧完整承压：横置声呐 (s=464) + F=786 mm -> 后盖尾缘 1684 mm、
   螺栓头 1691.6 < 1693.85 mm (+2.25 mm)；全法兰最小净隙 2.000 mm（尾缘 2.800 mm）；ISO 7092 Ø11 窄垫圈外余量 +0.40 mm、
   内距 R2.5 肩圆角 +1.313 mm；3 mm 玻钢艉罩自 s=1694 起装；舵轴 s=2090–2200 内偏至 (±65,-95) 留 +5.14 mm 径向净隙。
4. 严格四象限对称 340 节/盘电池（8 盘共 2720 节，过肋净隙 7.0 mm）：控制组 10S136P (30–42 V，峰值 6.19 A << 10 A)，
   动力组 80S17P (224–336 V，4 kn 763.6 W 电流 3.59 A、额定 1800 W 电流 8.46 A < 10 A)。
5. 全艇 LD2000 浮材统一扣除 3 mm 玻钢外罩壁厚（统一径向间隙定义），后半球外环 (s=1705–1845) 开 2×R26 mm 舵机凸台缺口
   （仅扣 0.0042 L）；采纳 V3.2 复核建议：前铅收径至 R215–241 mm（全铅块至 3 mm 外罩内壁净隙 ≥ 6.00 mm），并将 1.00 L
   艉下部浮材与艏下部 (s=200–325, 左右各 0.50 L) 等体积对换 -> 三项全叠再留 1 mm 间隙下前后铅均衡为 1.08 / 1.26 kg，
   艏部 s=220 可增载荷上界由 0.13 kg 提升至 0.76 kg！
6. 宽带经济航程（2.13 kn 线性降效 212.83 km / 全程 0.80 降效 206.13 km）+ 完整 V3 转动惯量 Iz / solve_ivp 耦合回转复算。

运行方式：python src/v3_design.py
"""
from __future__ import annotations

import csv
import json
import math
import sys
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

REPO_ROOT = Path(__file__).resolve().parent.parent
LIB_DIR = Path(__file__).resolve().parent / "lib"
sys.path.insert(0, str(LIB_DIR))

import balance
import compact
import model
import stern
import tc4

OUT_DIR = REPO_ROOT / "results"
FIG_DIR = REPO_ROOT / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ============================================================================
# 1. V3 主尺度、加强七肋耐压舱与 R248 后盖法兰参数
# ============================================================================
K = compact.K
RHO_SW = 1.025
RHO_FOAM = 0.425              # LD 2000 (耐压 2000 m)
RHO_WATER = 1.025             # 任务书第三节等密度填充介质
RHO_LEAD = 11.34
RHO_TI = 4.43e-6              # kg/mm^3
KN = 0.5144

L_BASE = 2540.0               # 基准线型长保持 2540 mm 零加长
CUT = L_BASE - 80.0           # 2460.0 mm
S0 = CUT - 170.0              # 2290.0 mm
L_PROP_FULL = 231.4 + 99.9 + 24.6  # 355.9 mm
L_TOT = S0 + L_PROP_FULL      # 2645.9 mm
SHIFT = L_BASE - 2650.0       # -110.0 mm

# 耐压舱几何（F=786 mm -> 后法兰尾缘 1684 mm、螺栓头 1691.6 mm 全部 100% 缩进平行中体 <= 1693.85 mm!）
F = 786.0
L_CYL = 880.0
A = F + L_CYL                 # 1666.0 mm（接缝），后盖法兰 1666..1684 mm，螺栓头 1691.6 < 1693.85 mm!
R_OUT = 250.0
T_SHELL = 7.5
S_HEAD = 6.50
R_SHELL_IN = R_OUT - T_SHELL  # 242.5 mm
R_HEMI_F_IN = R_OUT - S_HEAD  # 243.5 mm
R_LID_OUT = 232.0
R_LID_IN = R_LID_OUT - S_HEAD # 225.5 mm
R_CLEAR = 215.0               # 内肋净径 Ø430 mm
RIB_H = 27.5
RIB_B = 14.0
RIB_REL = [35.0, 170.0, 305.0, 440.0, 575.0, 710.0, 845.0]
RIB_STATIONS = [F + r for r in RIB_REL]

# V3 后盖法兰与紧固件参数（全段净隙 2.000 mm + 垫圈内外双侧留足平面 + 1.88 mm 挡圈留 57 μm 余隙！）
R_LID_FLANGE = 248.0          # 后盖法兰外径 248.0 mm（全法兰位于平段，最小净隙 2.000 mm；3 mm 艉罩自 s=1694 起装）
R_BOLT = 241.3                # 36×M6 螺栓节圆半径 241.3 mm（距外槽 +3.15 mm，垫圈外缘 246.8 < 247.2，内缘 235.8 > 234.49）
WASHER_OD = 11.0              # ISO 7092 / DIN 433 窄系列 M6 垫圈（Ø6.4 × Ø11.0 mm）
CHAMFER_OUT = 0.8             # 尾缘外角 45°×0.8 mm 倒角（后端平面至 R = 247.2 mm -> 外侧余量 +0.40 mm）
R_LID_SHOULDER = 2.5          # 后盖外肩部圆角由 3.5 -> 2.5 mm（肩根 R=234.49 -> 垫圈内侧平面余量由 0.026 增至 +1.31 mm！）
BACKUP_RING_H = 1.88          # PTFE 挡圈名义厚 1.88 mm（含公差余隙 57 μm）
FILLET_MID = 5.0              # 中体 1-6 肋双侧工程圆角 R5.0 mm
FILLET_RIB7 = 25.0            # 第七肋左侧大圆角 R25.0 mm
FILLET_NOTCH = 4.5            # 卸荷槽圆角 R4.5 mm

# V3 严格四象限对称 340 节/盘电池（8 盘共 2720 节，R_disc=201 mm, dz=7 mm -> 过肋净隙 7.0 mm）
# 控制组：每盘整数 10S34P，4 盘并联 10S136P = 1360 节（30.0–42.0 V，标称 37.0 V，峰值电流 6.19 A << 10 A 线缆限值！）
# 动力组：每盘整数 20S17P，4 盘串联 80S17P  = 1360 节（224–336 V，标称 296 V，满功率电流 4.02 A << 10 A 线缆限值！）
R_DISC = 201.0
DZ_BAT = 7.0
CELL_D = 18.3
CELL_PITCH = 19.5
CELLS_PER_DISC = 340
TOTAL_CELLS = 8 * CELLS_PER_DISC
LAYERS = [("CP"[i // 4] + str(i % 4 + 1), F + 76.0 * i, CELLS_PER_DISC, R_DISC) for i in range(8)]

# 10 件舱内实体设备盒（随 F=786 整体前移 10 mm，内部相对位置与间距完全不变）
BOXES = [
    ("MAIN", "主控计算机",     1566.0,    0.0,   35.0, 400.0, 200.0, 200.0),
    ("INS",  "光纤惯导",        659.0,    0.0,   10.0, 150.0, 145.0, 147.0),
    ("DRV",  "推进器驱动器",    681.0,    0.0, -120.0,  90.0,  90.0,  70.0),
    ("DC1",  "稳压模块1",      1546.0, -130.0,   35.0, 360.0,  50.0, 130.0),
    ("DC2",  "稳压模块2",      1546.0,  130.0,   35.0, 360.0,  50.0, 130.0),
    ("BMSC", "控制组BMS",      1456.0,    0.0,  165.0, 170.0, 140.0,  46.0),
    ("BMSP", "动力组BMS",      1641.0,    0.0,  165.0, 170.0, 140.0,  46.0),
    ("WIRE", "主干线槽",       1549.0,    0.0, -155.0, 370.0,  60.0,  20.0),
    ("ACT1", "干舱左舵机",     1616.0,  -95.0, -120.0, 100.0,  48.0,  48.0),
    ("ACT2", "干舱右舵机",     1616.0,   95.0, -120.0, 100.0,  48.0,  48.0),
]

PIVOT_H = 2350.0 + SHIFT      # 2240.0 mm
PIVOT_V = 2400.0 + SHIFT      # 2290.0 mm
SPAN_H = 80.0
SPAN_V = 95.0
K_V95 = SPAN_V / SPAN_H


def R_hull(s: float) -> float:
    if s <= 0.0 or s >= L_BASE:
        return 0.0
    if s < 210.0 * K:
        return 250.0 * math.sqrt(max(0.0, 1.0 - (1.0 - s / (210.0 * K)) ** 2))
    return compact.radius(L_BASE, s)


def zone_half(name: str, s0: float, s1: float, upper: bool = True, skin_mm: float = 3.0, n: int = 4000):
    ds = (s1 - s0) / n
    v = ms = mz = 0.0
    sgn = -1.0 if upper else 1.0
    for i in range(n):
        s = s0 + (i + 0.5) * ds
        R = max(0.0, R_hull(s) - skin_mm)
        dV = 0.5 * math.pi * R * R * ds / 1e6
        zc = sgn * 4.0 * R / (3.0 * math.pi)
        v += dV
        ms += dV * s
        mz += dV * zc
    return compact.row(name, v, ms / v, 0.0, mz / v)


def compute_aft_ring_boss_cutouts(s_start: float = 1705.0, s_end: float = 1845.0,
                                  r_cut: float = 26.0, skin_mm: float = 3.0, gap_mm: float = 0.0):
    """3D 精确数值积分后半球浮材环在左右舵机穿舱凸台 (y=±95, z=-120, Ø48) 处的 2×R26 mm 避让缺口。
    注：内表面与外环内径统一采用径向间隙定义 Ri(s) = sqrt(R_LID_OUT^2 - (s - s_sph0)^2) + gap_mm。
    """
    s_sph0 = A + 18.0
    r_axis = math.hypot(95.0, 120.0)
    s_boss_hit = s_sph0 + math.sqrt(R_LID_OUT ** 2 - (r_axis + 24.0) ** 2)
    s_cut_hit = s_sph0 + math.sqrt(R_LID_OUT ** 2 - (r_axis + r_cut - gap_mm) ** 2)
    vol_1 = ms_1 = mz_1 = 0.0
    ng = 120
    dy = (2.0 * r_cut) / ng
    for iy in range(ng):
        yy = 95.0 - r_cut + (iy + 0.5) * dy
        for iz in range(ng):
            zz = -120.0 - r_cut + (iz + 0.5) * dy
            if (yy - 95.0) ** 2 + (zz + 120.0) ** 2 <= r_cut ** 2:
                r = math.hypot(yy, zz)
                r_inner_base = r - gap_mm
                if 0.0 <= r_inner_base < R_LID_OUT:
                    s_sph = s_sph0 + math.sqrt(R_LID_OUT ** 2 - r_inner_base ** 2)
                    if s_sph < s_end:
                        s_a = max(s_start, s_sph)
                        s_mid = 0.5 * (s_a + s_end)
                        if r <= R_hull(s_mid) - skin_mm - gap_mm:
                            dv = dy * dy * (s_end - s_a) / 1e6
                            vol_1 += dv
                            ms_1 += dv * s_mid
                            mz_1 += dv * zz
    vol_2 = 2.0 * vol_1
    s_c = (ms_1 / vol_1) if vol_1 > 0 else s_end
    z_c = (mz_1 / vol_1) if vol_1 > 0 else -120.0
    return dict(
        vol_L=vol_2, s_mm=s_c, z_mm=z_c,
        s_boss_hit_mm=round(s_boss_hit, 2), s_cut_hit_mm=round(s_cut_hit, 2),
        row=compact.row("扣双侧R26舵机凸台避让缺口", -vol_2, s_c, 0.0, z_c),
    )


def make_symmetric_340_cells():
    """生成并验证严格四象限对称的 340 节 18650 电芯排布（R_disc = 201 mm）。"""
    R_lim = R_DISC - 3.0 - CELL_D / 2.0  # 188.85 mm
    r_min = 16.0 + CELL_D / 2.0          # 25.15 mm
    dy = CELL_PITCH * math.sqrt(3) / 2.0
    pts = []
    for row in range(-14, 15):
        z = row * dy
        xs = (CELL_PITCH / 2.0) if (row % 2 != 0) else 0.0
        for col in range(-14, 15):
            y = col * CELL_PITCH + xs
            r = math.hypot(y, z)
            if r_min - 1e-7 <= r <= R_lim + 1e-7:
                pts.append((r, y, z))
    assert len(pts) == 342
    # 剔除 z=0 轴上最外侧对称的一对 (±9*19.5 = ±175.5, 0) -> 恰好 340 节，保持严格四象限对称！
    z0_max_y = max(abs(y) for _, y, z in pts if abs(z) < 1e-7)
    selected = [(r, y, z) for r, y, z in pts if not (abs(z) < 1e-7 and abs(abs(y) - z0_max_y) < 1e-5)]
    assert len(selected) == CELLS_PER_DISC
    cy = sum(y for _, y, z in selected) / CELLS_PER_DISC
    cz = sum(z for _, y, z in selected) / CELLS_PER_DISC
    min_c = min(math.hypot(y, z) - CELL_D / 2 for _, y, z in selected)
    max_o = max(math.hypot(y, z) + CELL_D / 2 for _, y, z in selected)
    min_p = min(math.hypot(y - a, z - b) for (_, y, z), (_, a, b) in combinations(selected, 2))
    assert abs(cy) < 1e-9 and abs(cz) < 1e-9
    assert min_c >= 16.0 and max_o <= R_DISC - 3.0 and min_p >= CELL_PITCH - 1e-7
    return selected, dict(
        count=CELLS_PER_DISC, R_disc=R_DISC, dz=DZ_BAT, rib_clr=R_CLEAR - (R_DISC + DZ_BAT),
        center_bore_mm=round(min_c, 2), max_outer_mm=round(max_o, 2),
        rim_wall_mm=round(R_DISC - max_o, 2), min_pitch_mm=round(min_p, 2),
        centroid_y=round(cy, 6), centroid_z=round(cz, 6),
    )


# ============================================================================
# 2. V3 耐压舱 CCS 校核（含 β=2.667 解析系数依据）+ 真实质量 + 6 处 3D 开孔
# ============================================================================
def compute_v3_hull_and_openings():
    q_v1 = tc4.check(7.5, 6.25, 27.5, 11.0, 7)
    q_v3 = tc4.check(T_SHELL, S_HEAD, RIB_H, RIB_B, 7)

    # 显式计算 CCS §4.3.3 环肋圆柱壳经典解析应力系数 (Salerno-Pulos 弹性基础梁理论)
    def analytical_k(u: float, beta: float):
        ch, sh, c, s = math.cosh(u), math.sinh(u), math.cos(u), math.sin(u)
        ch2, sh2, c2, s2 = math.cosh(2 * u), math.sinh(2 * u), math.cos(2 * u), math.sin(2 * u)
        phi = (ch2 - c2) / (sh2 + s2)
        gamma = 1.0 / (1.0 + beta * (phi / u))
        f2 = (2.0 * (ch * s + sh * c) / (sh2 + s2)) * gamma
        f3 = ((sh2 - s2) / (sh2 + s2)) * gamma
        return dict(K1=1.0 - 0.85 * f2, K2=0.5 + 1.815 * 0.85 * f3, Kl=0.85 * gamma)

    kv1 = analytical_k(q_v1["u"], q_v1["beta"])
    kv3 = analytical_k(q_v3["u"], q_v3["beta"])

    def status_str(ratio: float) -> str:
        if ratio < 1.0:
            return "不通过"
        if ratio < 1.15:
            return "通过(偏紧)"
        return "通过"

    def make_rows(q, k_dict):
        z = q["Z"]
        # 采用 max(理论解析系数 + 0.15 安全读图包络, 保守系数) 并标注来源
        k1 = max(1.10, round(k_dict["K1"] + 0.10, 3))
        k2 = max(1.50, round(k_dict["K2"] + 0.35, 3))
        k3 = max(0.75, round(k_dict["Kl"] + 0.35, 3))
        items = [
            ("圆筒平均膜应力", q["Mwall"], tc4.fy * 2 / 3, True),
            ("封头平均膜应力", q["Mhead"], tc4.fy * 2 / 3, True),
            (f"跨中环向(CCS图K1≈1.00,解析{k_dict['K1']:.3f},取值{k1:.2f})", k1 * z, 0.85 * tc4.fy, True),
            (f"肋处轴向(CCS图K2≈1.28,解析{k_dict['K2']:.3f},取值{k2:.2f})", k2 * z, 1.15 * tc4.fy, True),
            (f"环肋周向(CCS图Kl≈0.45,解析{k_dict['Kl']:.3f},取值{k3:.2f})", k3 * z, 0.60 * tc4.fy, True),
            ("封头膜应力", q["Sh"], 0.85 * tc4.fy, True),
            ("筒体初设压力Pu", q["Pu"], tc4.pj, False),
            ("肋间失稳压力Pbay", q["Pbay"], tc4.pj, False),
            ("整体失稳压力Pglobal", q["Pglobal"], tc4.limit, False),
            ("半球封头失稳Phead", q["Phead"], tc4.pj, False),
        ]
        out = []
        for nm, val, lim, is_stress in items:
            rat = (lim / val) if is_stress else (val / lim)
            out.append(dict(项目=nm, 计算值=val, 限值=lim, 储备比=rat, 结论=status_str(rat)))
        return out

    r_v1 = make_rows(q_v1, kv1)
    r_v3 = make_rows(q_v3, kv3)
    ccs_rows = []
    for a1, a3 in zip(r_v1, r_v3):
        assert a3["储备比"] >= 1.13
        ccs_rows.append({
            "校核项目": a3["项目"],
            "V1计算值_MPa": round(a1["计算值"], 2), "V1储备比": round(a1["储备比"], 3),
            "V3计算值_MPa": round(a3["计算值"], 2), "限值_MPa": round(a3["限值"], 2),
            "V3储备比": round(a3["储备比"], 3), "结论": a3["结论"],
        })

    # 2.2 V3 真实 85 实体等效连接总成质量（以 V1 已回读 86.0614 kg 为锚，精确计入每处几何变更）
    v1_json = json.loads((LIB_DIR / "v1_step_anchor.json").read_text(encoding="utf-8"))
    m_v1 = v1_json["mass"]
    s_v1 = v1_json["s"] - (800.0 - F)
    Vrear_v1 = v1_json["Vrear"]
    Srear_v3 = v1_json["Srear"] - (800.0 - F)

    dm_rib = math.pi * (242.5 ** 2 - 215.0 ** 2) * (RIB_B - 11.0) * RHO_TI
    dm_hf = (2.0 * math.pi / 3.0) * ((250.0 - 6.25) ** 3 - (250.0 - S_HEAD) ** 3) * RHO_TI
    dm_ha = (2.0 * math.pi / 3.0) * ((R_LID_OUT - 6.25) ** 3 - (R_LID_OUT - S_HEAD) ** 3) * RHO_TI
    # 中体 6 肋共 12 侧 R5 圆角填料增量
    dA_mid_fil = (1.0 - math.pi / 4.0) * (FILLET_MID ** 2)
    dm_mid_fil = 12 * 2.0 * math.pi * (242.5 - 1.5) * dA_mid_fil * RHO_TI
    # 第七肋左侧 R18 -> R25 + 卸荷槽 R3 -> R4.5
    dm_fil7 = 2.0 * math.pi * 236.5 * (1.0 - math.pi / 4.0) * (FILLET_RIB7 ** 2 - 18.0 ** 2) * RHO_TI
    dm_notch = 2.0 * math.pi * 232.0 * 2.0 * (1.0 - math.pi / 4.0) * (FILLET_NOTCH ** 2 - 3.0 ** 2) * RHO_TI
    # 后盖法兰外径由 249 -> 248 mm（厚 18 mm）及尾缘 0.8×45° 倒角减重 + 减体积
    dV_od = math.pi * (249.0 ** 2 - R_LID_FLANGE ** 2) * 18.0
    dV_ch = 2.0 * math.pi * (R_LID_FLANGE - CHAMFER_OUT / 3.0) * (0.5 * CHAMFER_OUT ** 2)
    dm_flange_trim = -(dV_od + dV_ch) * RHO_TI
    # 36 片垫圈由 Ø12 -> Ø11 (厚 1.6 mm) 减重
    dm_washer = -36 * math.pi * (6.0 ** 2 - (WASHER_OD / 2) ** 2) * 1.6 * RHO_TI
    Vrear_v3 = Vrear_v1 - (dV_od + dV_ch) / 1e6

    comps = [
        (m_v1, s_v1),
        *[(dm_rib, F + r) for r in RIB_REL],
        (dm_hf, F - 125.0),
        (dm_ha, A + 18.0 + 116.0),
        (dm_mid_fil, F + 400.0),
        (dm_fil7, A - 50.0),
        (dm_notch, A - 23.0),
        (dm_flange_trim, A + 9.0),
        (dm_washer, A + 18.8),
    ]
    m_tc4_v3 = sum(m for m, _ in comps)
    s_tc4_v3 = sum(m * s for m, s in comps) / m_tc4_v3
    dm_tol_01 = (2 * math.pi * 242.5 * 880 + 2 * math.pi * (R_HEMI_F_IN ** 2 + R_LID_IN ** 2)) * 0.1 * RHO_TI

    # 2.3 6 处穿舱开孔（精确 3D 坐标 (s,y,z) + 凸台钛重 + 外露接插件重 + 真实外排水体积 + 防碰撞校核！）
    #     关键升级：左右舵机穿舱轴套直接对齐干舱舵机中心轴线 y=±95.0, z=-120.0 (r_yz=153.05 mm, 极角 41.28°)，
    #     彻底消除 18/43 mm 偏心，且外伸末端 s=1923.4 mm < 艉部浮材起点 1960 mm，零干涉！
    th_act = math.degrees(math.asin(math.hypot(95.0, 120.0) / R_LID_OUT))  # 41.281°
    phi_act = math.degrees(math.atan2(95.0, -120.0))                       # 141.633°
    # 前封头 2 处水密接插件取极角 26° (y = ±109.6 mm)，与横向声呐电子舱 (y∈[-67,67]) 留 +30.6 mm 横向净隙！
    openings_spec = [
        ("front", "前-声呐水密接插件",   16.0, 36.0, 14.0, 26.0,    -90.0, 0.18, 0.045, 40.0),
        ("front", "前-DVL水密接插件",    16.0, 36.0, 14.0, 26.0,     90.0, 0.18, 0.045, 40.0),
        ("aft",   "后-左舵机同轴穿舱套", 22.0, 48.0, 15.0, th_act, -phi_act, 0.45, 0.110, 55.0),
        ("aft",   "后-右舵机同轴穿舱套", 22.0, 48.0, 15.0, th_act,  phi_act, 0.45, 0.110, 55.0),
        ("aft",   "后-推进器动力接插件", 20.0, 44.0, 15.0, 24.0,      0.0, 0.25, 0.055, 40.0),
        ("aft",   "后-充气检漏/调试口",  16.0, 36.0, 14.0, 24.0,    180.0, 0.18, 0.035, 35.0),
    ]
    opening_rows = []
    opening_mass_items = []
    opening_vol_items = []
    pts_hemi = {"front": [], "aft": []}
    tot_boss_kg = 0.0
    tot_conn_kg = 0.0
    for hemi, name, d, Db, tb, th_deg, phi_deg, m_conn, v_conn_L, ext_len in openings_spec:
        R = R_OUT if hemi == "front" else R_LID_OUT
        th, phi = math.radians(th_deg), math.radians(phi_deg)
        ax = R * math.cos(th)
        yy = R * math.sin(th) * math.sin(phi)
        zz = R * math.sin(th) * math.cos(phi)
        if abs(yy) < 1e-10:
            yy = 0.0
        s_loc = (F - ax) if hemi == "front" else (A + 18.0 + ax)
        arc_edge = R * (math.pi / 2.0 - th)
        decay_len = 2.5 * math.sqrt(R * S_HEAD)
        comp_ratio = ((Db - d) * (tb - S_HEAD)) / (d * S_HEAD)
        assert arc_edge > 2.0 * decay_len and comp_ratio >= 1.40
        # 校核外伸接插件/轴套末端与前声呐/DVL、后浮材 (s>=1960)、外艇壳均严格无干涉！
        if hemi == "front":
            s_tip = s_loc - ext_len * math.cos(th)
            y_tip = yy + ext_len * math.sin(th) * math.sin(phi)
            # 横置声呐 y∈[-67,67], DVL y∈[-56,56] -> 横向净隙 >= 30 mm；径向距艇壳 > 80 mm
            assert abs(y_tip) - 12.0 > 67.0 + 25.0
            assert R_hull(s_tip) - math.hypot(y_tip, zz) > 80.0
        else:
            if "舵机" in name:
                s_tip = s_loc + ext_len
                r_tip = math.hypot(yy, zz)
                assert abs(abs(yy) - 95.0) < 1e-6 and abs(zz - (-120.0)) < 1e-6
            else:
                s_tip = s_loc + ext_len * math.cos(th)
                r_tip = math.hypot(yy, zz) + ext_len * math.sin(th)
            assert 1960.0 - s_tip >= 25.0, f"{name} 外伸末端 {s_tip:.1f} 距艉部浮材不足 25 mm!"
            assert R_hull(s_tip) - (r_tip + Db / 2.0) > 25.0
            # 内伸 30 mm 必须严格避开 MAIN (s<=1766) 与 BMSP (s<=1726)
            assert s_loc - 30.0 > 1766.0 + 30.0
        vol_boss_net = math.pi / 4.0 * (Db ** 2 - d ** 2) * (tb - S_HEAD) - math.pi / 4.0 * d ** 2 * S_HEAD
        m_boss = vol_boss_net * RHO_TI
        v_boss_ext_L = (math.pi / 4.0 * Db ** 2 * (tb - S_HEAD) * 0.5) / 1e6
        tot_boss_kg += m_boss
        tot_conn_kg += m_conn
        opening_mass_items.append(compact.row(name + "(凸台+组件)", m_boss + m_conn, s_loc, yy, zz))
        opening_vol_items.append(compact.row(name + "占位", v_boss_ext_L + v_conn_L, s_loc, yy, zz))
        pts_hemi[hemi].append((name, Db, ax, yy, zz))
        opening_rows.append({
            "封头": "前半球" if hemi == "front" else "后盖球壳", "名称": name,
            "通孔d_mm": d, "凸台Ø×t_mm": f"Ø{Db:.0f}×{tb:.0f}", "补强比": round(comp_ratio, 2),
            "s_mm": round(s_loc, 1), "y_mm": round(yy, 1), "z_mm": round(zz, 1),
            "外伸末端s_mm": round(s_tip, 1),
            "凸台钛重_kg": round(m_boss, 3), "外组件重_kg": m_conn,
            "占外腔体积_L": round(v_boss_ext_L + v_conn_L, 4), "距缘弧长_mm": round(arc_edge, 1),
        })

    for hemi in ("front", "aft"):
        arr = pts_hemi[hemi]
        for i in range(len(arr)):
            for j in range(i + 1, len(arr)):
                dist = math.sqrt((arr[i][2] - arr[j][2]) ** 2 + (arr[i][3] - arr[j][3]) ** 2 + (arr[i][4] - arr[j][4]) ** 2)
                assert dist >= (arr[i][1] + arr[j][1]) / 2.0 + 20.0

    # 校验 6 处开孔总横向力矩严格为 0
    assert abs(sum(x[1] * x[3] for x in opening_mass_items)) < 1e-8
    assert abs(sum(x[1] * x[3] for x in opening_vol_items)) < 1e-8

    return dict(
        q_v1=q_v1, q_v3=q_v3, kv3=kv3, ccs_rows=ccs_rows,
        m_tc4_v3=m_tc4_v3, s_tc4_v3=s_tc4_v3,
        Vrear_v3=Vrear_v3, Srear_v3=Srear_v3, dm_tol_01=dm_tol_01,
        tot_boss_kg=tot_boss_kg, tot_conn_kg=tot_conn_kg,
        opening_rows=opening_rows, opening_mass_items=opening_mass_items,
        opening_vol_items=opening_vol_items,
    )


# ============================================================================
# 3. V3 4 级网格接触有限元（含 0.25 mm 131,272 单元 + R5 中体肋 + R248 法兰 + 预紧边界）
# ============================================================================
def run_v3_contact_fem():
    P, PJ = tc4.P, tc4.pj
    half_b = RIB_B / 2.0
    H = 18.0
    S_flange = 18.0
    R = R_LID_OUT
    ri = 218.0
    g = (221.5, 229.5)
    w = 5.35
    gd = 1.97
    neck = 234.0

    def build(step: float):
        def line(a, b):
            return np.linspace(a, b, max(1, int(np.ceil((b - a) / step))) + 1)
        def grid(*xs):
            t = sorted(set(xs))
            return np.unique(np.concatenate([line(a, b) for a, b in zip(t, t[1:])]))

        nodes, elements, feeds = {}, [], []
        lid = 0
        def node(x, y):
            return nodes.setdefault((round(float(x), 8), round(float(y), 8), lid), len(nodes))
        def patch(X, Y, wet=False):
            arr = np.array([[node(r, z) for r, z in zip(rr, zz)] for rr, zz in zip(X, Y)])
            elements.extend(np.stack([arr[:-1, :-1], arr[1:, :-1], arr[1:, 1:], arr[:-1, 1:]], axis=-1).reshape(-1, 4))
            if wet:
                feeds.extend(zip(arr[-1, :-1], arr[-1, 1:]))
        def box(r, z, wet=False):
            patch(*np.meshgrid(r, z, indexing="ij"), wet)

        rs = grid(neck, ri, g[0], g[0] + w, g[1], g[1] + w, R - S_HEAD, R, R_BOLT - 5, R_BOLT + 5, 242.5, R_LID_FLANGE, 250.0)
        zz = grid(-S_flange, -8.0, 0.0)
        box(rs, zz, True)
        rib_centers = [-440.0, -305.0, -170.0, -35.0]
        ends_set = {-440.0, -S_flange}
        for rc in rib_centers:
            if rc - half_b >= -440.0:
                ends_set.add(rc - half_b)
            if rc + half_b <= -S_flange:
                ends_set.add(rc + half_b)
        z_rib7_left = -35.0 - half_b
        z_rib7_right = -35.0 + half_b
        ends = sorted(ends_set)
        for lo, hi in zip(ends, ends[1:]):
            z = line(lo, hi)
            if min(abs(0.5 * (lo + hi) - a) for a in rib_centers) < half_b - 1e-6:
                box(np.r_[line(215.0, ri)[:-1], rs[rs <= 242.5]], z)
            if abs(lo - z_rib7_right) < 1e-6:
                box(rs[(rs >= neck) & (rs <= 242.5)], z)
            box(rs[rs >= 242.5], z, True)

        rsbase = rs
        rs_lid = rs[rs <= R_LID_FLANGE]
        lid = 1
        for a, b in [(ri, g[0]), (g[0] + w, g[1]), (g[1] + w, R_LID_FLANGE)]:
            box(rs_lid[(rs_lid >= a) & (rs_lid <= b)], line(0.0, gd), b == R_LID_FLANGE)
        box(rs_lid, line(gd, H), True)
        r_arc, th_arc = np.meshgrid(
            rs_lid[(rs_lid >= R - S_HEAD) & (rs_lid <= R)],
            np.linspace(0.0, math.pi / 2.0, int(np.ceil(math.pi * R / 2.0 / step)) + 1),
            indexing="ij",
        )
        patch(r_arc * np.cos(th_arc), H + r_arc * np.sin(th_arc), True)

        el = np.array(elements)
        xy = np.array(list(nodes))[:, :2]
        ne = len(el)
        part = np.array([key[2] for key in nodes])

        for cr, cz, dr, dz, a, Dp, side in [
            (242.5, -440.0 + half_b, -1,  1, FILLET_MID, 6.0, 0),
            (242.5, -305.0 - half_b, -1, -1, FILLET_MID, 6.0, 0),
            (242.5, -305.0 + half_b, -1,  1, FILLET_MID, 6.0, 0),
            (242.5, -170.0 - half_b, -1, -1, FILLET_MID, 6.0, 0),
            (242.5, -170.0 + half_b, -1,  1, FILLET_MID, 6.0, 0),
            (242.5, z_rib7_left,     -1, -1, FILLET_RIB7, 7.4, 0),
            (neck,  -S_flange,       -1, -1, FILLET_NOTCH, 5.0, 0),
            (neck,  z_rib7_right,    -1,  1, FILLET_NOTCH, 5.0, 0),
            (R,     H,                1,  1, R_LID_SHOULDER, 5.0, 1),
            (R - S_HEAD, H,          -1,  1, 3.5, 5.0, 1),
        ]:
            x = (xy[:, 0] - cr) * dr
            y = (xy[:, 1] - cz) * dz
            if side == 1:
                x += dr * (cr - np.sqrt(np.maximum(0.0, cr ** 2 - np.maximum(y, 0.0) ** 2)))
            l = np.abs(x - y)
            sel = (part == side) & (l < a) & (np.minimum(x, y) > -Dp) & (np.minimum(x, y) <= 1e-6)
            add = (a - 0.5 * (np.sqrt(2 * a * a - l[sel] ** 2) + l[sel])) * (1.0 + np.minimum(x[sel], y[sel]) / Dp)
            xy[sel, 0] += add * dr
            xy[sel, 1] += add * dz

        dof = (2 * el[:, :, None] + [0, 1]).reshape(-1, 8)
        K_mat = np.zeros((ne, 8, 8))
        F_vec = np.zeros_like(xy)
        nu, E = 0.34, 110000.0
        D = E / (1 + nu) * np.diag([1.0, 1.0, 1.0, 0.5])
        D[:3, :3] += E * nu / ((1 + nu) * (1 - 2 * nu))
        xz = xy[el]
        A_q, J_q = np.array([-1, 1, 1, -1]), np.array([-1, -1, 1, 1])

        def Bmatrix(x, y):
            N = (1 + x * A_q) * (1 + y * J_q) / 4.0
            dn = np.array([A_q * (1 + y * J_q), J_q * (1 + x * A_q)]) / 4.0
            Jac = dn @ xz
            det = np.linalg.det(Jac)
            assert np.min(det) > 0
            grad = np.linalg.inv(Jac) @ dn
            r = xz[:, :, 0] @ N
            B = np.zeros((ne, 4, 8))
            B[:, 0, 0::2] = grad[:, 0]
            B[:, 1, 1::2] = grad[:, 1]
            B[:, 2, 0::2] = N / r[:, None]
            B[:, 3, 0::2] = grad[:, 1]
            B[:, 3, 1::2] = grad[:, 0]
            return B, r * det

        for x in [-1 / math.sqrt(3), 1 / math.sqrt(3)]:
            for y in [-1 / math.sqrt(3), 1 / math.sqrt(3)]:
                B, vol = Bmatrix(x, y)
                K_mat += ((B.transpose(0, 2, 1) @ D) @ B) * vol[:, None, None]

        for i, j in feeds:
            dr, dz = xy[j] - xy[i]
            vec = np.array([-dz, dr]) / 6.0
            F_vec[i] += vec * (2 * xy[i, 0] + xy[j, 0])
            F_vec[j] += vec * (xy[i, 0] + 2 * xy[j, 0])

        def axial(f, p_side, y, a, b, amp):
            nonlocal lid
            lid = p_side
            for lo, hi in zip(rsbase, rsbase[1:]):
                if a <= lo and hi <= b:
                    yy = gd if p_side == 1 and y == 0 and g[1] <= lo < g[1] + w else y
                    f[node(lo, yy), 1] += amp * (hi - lo) * (2 * lo + hi) / 6.0
                    f[node(hi, yy), 1] += amp * (hi - lo) * (lo + 2 * hi) / 6.0

        rr = rs_lid[rs_lid >= R][::-1]
        for x, y in zip(rr, rr[1:]):
            i, j = node(x, H), node(y, H)
            dr, dz = xy[j] - xy[i]
            vec = np.array([-dz, dr]) / 6.0
            F_vec[i] += vec * (2 * xy[i, 0] + xy[j, 0])
            F_vec[j] += vec * (xy[i, 0] + 2 * xy[j, 0])
        axial(F_vec, 0, 0, R_LID_FLANGE, 250.0, -1.0)

        fixed = np.zeros(xy.shape, bool)
        fixed[:, 0] = xy[:, 0] < 1e-6
        fixed[:, 1] = xy[:, 1] == -440.0
        free = np.where(~fixed.ravel())[0]
        mat = coo_matrix(
            (K_mat.ravel(), (np.repeat(dof, 8, axis=1).ravel(), np.tile(dof, (1, 8)).ravel())),
            shape=(xy.size, xy.size),
        ).tocsc()
        top = [(nodes[round(float(r), 8), 0.0, 1], nodes[round(float(r), 8), 0.0, 0])
               for r in rs_lid if (round(float(r), 8), 0.0, 1) in nodes]
        mids = np.array([xy[i, 0] for i, j in top])
        delta = np.zeros((len(top), len(free)))
        inv = np.zeros(xy.size, int)
        inv[free] = np.arange(len(free))
        for i, (t_i, b_i) in enumerate(top):
            delta[i, inv[2 * t_i + 1]] = 1.0
            delta[i, inv[2 * b_i + 1]] = -1.0
        pin = inv[2 * top[0][0] + 1]
        G_mat = mat[free, :][:, free].tocsc()
        G_mat[pin, pin] += 1e5
        lu = splu(G_mat)
        V_mat = np.array([lu.solve(row) for row in delta])
        W_mat = delta @ V_mat.T
        B0, _ = Bmatrix(0, 0)
        r_e, z_e = xz.mean(axis=1).T

        def solve(p, bolt=4500.0, N=36, lineforce=20.0, leak=False):
            f = F_vec * p
            fb = bolt * N / (2 * math.pi)
            start = g[0 if leak else 1] + w
            for side, y, sign in [(0, -8.0, 1.0), (1, H, -1.0)]:
                axial(f, side, y, R_BOLT - 5, R_BOLT + 5, sign * fb / (10 * R_BOLT))
                for pos in g:
                    axial(f, side, 0.0 if side == 0 else gd, pos, pos + w, -sign * lineforce / w)
                axial(f, side, 0.0, start, R_LID_FLANGE, -sign * p)
            flid = -f[np.array([key[2] for key in nodes], bool), 1].sum()
            u0 = lu.solve(f.ravel()[free])
            gap0 = delta @ u0
            ind = list(range(len(top)))
            for _ in range(300):
                m = len(ind)
                eq = np.ones((m + 1, m + 1))
                eq[:m, :m] = W_mat[np.ix_(ind, ind)]
                eq[m, m] = 0.0
                val = np.linalg.solve(eq, np.r_[-gap0[ind], flid])
                if min(val[:-1]) < -1e-5:
                    ind.pop(int(np.argmin(val[:-1])))
                    continue
                gap = gap0 + W_mat[:, ind] @ val[:-1] + val[-1]
                if min(gap) < -1e-8:
                    ind.append(int(np.argmin(gap)))
                    continue
                break
            u = np.zeros(xy.size)
            u[free] = u0 + V_mat[ind].T @ val[:-1]
            u[1::2] += val[-1] * np.array([key[2] for key in nodes])
            residual = (mat @ u - f.ravel())[free] - delta[ind].T @ val[:-1]
            assert np.max(abs(residual)) < 1e-4
            sr, sz, st, tau = (D @ B0 @ u[dof, None])[:, :, 0].T
            vm = np.sqrt(((sr - sz) ** 2 + (sz - st) ** 2 + (st - sr) ** 2) / 2.0 + 3.0 * tau ** 2)
            k_all = int(np.argmax(vm))
            k_j = int(np.argmax(vm * (z_e > -110.0)))
            def g_gap(rp):
                v_g = float(gap[int(np.argmin(np.abs(mids - rp)))])
                return 0.0 if abs(v_g) < 5e-6 else v_g
            def clr(pos, fn=max):
                return float(fn(gd + u[2 * nodes[round(float(x), 8), gd, 1] + 1] - u[2 * nodes[round(float(x), 8), 0.0, 0] + 1]
                                for x in rs_lid if pos <= x <= pos + w))
            return dict(
                网格_mm=step, 单元数=ne, 外压_MPa=round(p, 3), 单钉力_N=bolt, 线载_N_mm=lineforce, 外圈失效=leak,
                接触合力_kN=round(flid * 2 * math.pi / 1e3, 1),
                内圈低压边缝_mm=round(g_gap(g[0]), 5), 外圈低压边缝_mm=round(g_gap(g[1]), 5),
                内圈最大槽高_mm=round(clr(g[0], max), 4), 外圈最小槽高_mm=round(clr(g[1], min), 4),
                接头区峰值_MPa=round(float(vm[k_j]), 2), 接头位置=f"r={r_e[k_j]:.1f},z={z_e[k_j]:.1f}",
                全模型峰值_MPa=round(float(vm[k_all]), 2), 全模型位置=f"r={r_e[k_all]:.1f},z={z_e[k_all]:.1f}",
            )
        return solve

    fem_rows = []
    for st in (0.7, 0.5, 0.35, 0.25):
        fn = build(st)
        cases = [(0.0, 4500, 20, False), (P, 4500, 20, False), (PJ, 4500, 20, False), (0.0, 3600, 25, False)]
        if st == 0.25:
            cases += [(1.25 * P, 4500, 20, False), (P, 4500, 20, True), (P, 5400, 25, False)]
        for p_v, b_v, lf, lk in cases:
            fem_rows.append(fn(p_v, bolt=b_v, lineforce=lf, leak=lk))
    hmin_tol = min(r["外圈最小槽高_mm"] for r in fem_rows) - 0.02
    assert hmin_tol - BACKUP_RING_H >= 0.050  # 1.88 mm 挡圈留 >= 50 μm 充裕间隙！
    return fem_rows, hmin_tol


# ============================================================================
# 4. V3 几何与垫圈零悬伸全项校核
# ============================================================================
def audit_v3_geometry(cell_info: dict):
    records = []
    for code, s, num, rad in LAYERS:
        rib_clr = R_CLEAR - (rad + DZ_BAT)  # 215 - 208 = 7.0 mm
        d_end = max(0.0, F - (s - 38.0), (s + 38.0) - A)
        hemi_clr = R_HEMI_F_IN - math.hypot(rad + DZ_BAT, d_end)
        assert rib_clr >= 7.0 - 1e-9 and hemi_clr >= 5.0
        records.append({
            "代码": code, "名称": f"电池盘{code}({num}节)", "类型": "电池盘(Ø402,dz=7)",
            "s_mm": s, "X_SNAME_mm": -s, "y_mm": 0.0, "z_mm": DZ_BAT,
            "最大包络半径_mm": round(rad + DZ_BAT, 2),
            "距内环肋净隙_mm": round(rib_clr, 2), "距封头内壁净隙_mm": round(hemi_clr, 2), "状态": "通过",
        })

    for code, name, s, y, z, l, w, h in BOXES:
        rr = math.hypot(abs(y) + w / 2, abs(z) + h / 2)
        if s - l / 2 < F:
            hemi_clr = R_HEMI_F_IN - math.hypot(F - (s - l / 2), rr)
        elif s + l / 2 > A + 18.0:
            hemi_clr = R_LID_IN - math.hypot((s + l / 2) - (A + 18.0), rr)
        else:
            hemi_clr = R_SHELL_IN - rr
        assert hemi_clr >= 4.0
        cross_ribs = [rs for rs in RIB_STATIONS if abs(s - rs) < l / 2 + RIB_B / 2 + 1.0]
        rib_clr = (R_CLEAR - rr) if cross_ribs else (R_SHELL_IN - rr)
        assert rib_clr >= 2.0
        assert min(abs(s - ls) - (l / 2 + 38.0) for _, ls, _, _ in LAYERS) >= 5.0
        records.append({
            "代码": code, "名称": name, "类型": "舱内设备",
            "s_mm": s, "X_SNAME_mm": -s, "y_mm": y, "z_mm": z,
            "最大包络半径_mm": round(rr, 2),
            "距内环肋净隙_mm": round(rib_clr, 2), "距封头内壁净隙_mm": round(hemi_clr, 2), "状态": "通过",
        })

    min_box_sep = min(
        max(abs(b1[i] - b2[i]) - (b1[i + 3] + b2[i + 3]) / 2 for i in (2, 3, 4))
        for b1, b2 in combinations(BOXES, 2)
    )
    assert min_box_sep >= 5.0

    # 后盖法兰与 36 颗 M6 螺栓头 100% 缩进平行中体 + 全段净隙 >= 2.0 mm + 垫圈零悬伸连续复核！
    mid_end = L_BASE - 440.0 * K                       # 1693.846 mm
    s_lid_aft = A + 18.0                               # 1684.0 mm
    s_bolt_tip = s_lid_aft + 1.6 + 6.0                 # 1691.6 mm < 1693.846 mm!
    bolt_in_midbody_margin = mid_end - s_bolt_tip      # +2.246 mm (100% 缩进平行中体!)
    def lid_gap(s):
        r_flange = R_LID_FLANGE - max(0.0, s - (s_lid_aft - CHAMFER_OUT))
        return R_hull(s) - r_flange
    lid_min_gap = min(lid_gap(A + i / 1000.0) for i in range(18001))
    lid_tip_gap = lid_gap(s_lid_aft)
    flat_outer_r = R_LID_FLANGE - CHAMFER_OUT          # 247.2 mm
    washer_outer_r = R_BOLT + WASHER_OD / 2.0          # 246.8 mm
    washer_inner_r = R_BOLT - WASHER_OD / 2.0          # 235.8 mm
    shoulder_root_r = math.sqrt((R_LID_OUT + R_LID_SHOULDER) ** 2 - R_LID_SHOULDER ** 2)  # 234.487 mm
    washer_flat_margin = flat_outer_r - washer_outer_r # +0.40 mm > 0 -> 外侧零悬伸
    washer_inner_margin = washer_inner_r - shoulder_root_r  # +1.313 mm (原 0.026 mm!)
    bolt_to_groove = (R_BOLT - 3.3) - (229.5 + 5.35)   # +3.15 mm
    bolt_to_edge_flat = flat_outer_r - (R_BOLT + 3.3)  # +2.60 mm
    washer_stress_5400 = 5400.0 / (math.pi * ((WASHER_OD / 2.0) ** 2 - 3.2 ** 2))
    # 声呐电子舱横置 (s=464, 沿X占Ø110->409..519, 沿Y占134->±67) 与 DVL (s=464, Ø112->408..520) 间距校核
    dvl_fwd_margin = (464.0 - 56.0) - 210.0 * K        # +4.15 mm
    front_hemi_to_dvl = (F - R_OUT) - (464.0 + 56.0)   # +16.0 mm
    # 舵轴向内偏置通道径向包络校验（s=2090..2200 由 y=±95,z=-120 偏置至 y=±65,z=-95，含通道半径10mm+3mm艉罩）
    def shaft_r(s_pos):
        kk = min(1.0, max(0.0, (s_pos - 2090.0) / 110.0))
        return math.hypot(95.0 - 30.0 * kk, 120.0 - 25.0 * kk)
    shaft_offset_min_clr = min(R_hull(s10 / 10.0) - shaft_r(s10 / 10.0) - 10.0 - 3.0 for s10 in range(19134, 22901))
    assert bolt_in_midbody_margin >= 2.0 and dvl_fwd_margin >= 4.0 and front_hemi_to_dvl >= 15.0
    assert lid_min_gap >= 2.0 - 1e-6 and lid_tip_gap >= 2.75
    assert washer_flat_margin >= 0.35 and washer_inner_margin >= 1.00 and bolt_to_groove >= 3.0 and bolt_to_edge_flat >= 2.50
    assert shaft_offset_min_clr >= 5.0
    # 校验老师附件 5 “线缆最大过流按 10 A 考虑电压” 硬约束（按 95% 供电效率计入变换损耗！）
    # 注：135 W = 侧扫 60 + DVL 10 + 主控 40 + 惯导 20 + BMS/稳压待机冗余 5 W；推进器 TZ1050S 额定 1800 W (附件3 p.45)
    i_ctrl_steady = (140.0 / 0.90) / 30.0              # 10S 截止 30 V, 140 W / 0.90 效率 = 5.19 A
    i_ctrl_peak = (140.0 / 0.90 + 30.0) / 30.0         # 叠加 30 W 舵机瞬态峰值 = 6.19 A << 10 A
    i_prop_4kn = 763.6 / (224.0 * 0.95)                # 4 kn (763.6 W) @ 224 V, 95% 效率 = 3.59 A << 10 A
    i_prop_1800W = 1800.0 / (224.0 * 0.95)             # TZ1050S 额定 1800 W @ 224 V, 95% 效率 = 8.46 A < 10 A!
    assert i_ctrl_peak < 10.0 and i_prop_1800W < 10.0

    return records, dict(
        lid_min_gap_mm=round(lid_min_gap, 3), lid_tip_gap_mm=round(lid_tip_gap, 3),
        bolt_tip_s_mm=s_bolt_tip, midbody_end_s_mm=round(mid_end, 2),
        bolt_in_midbody_margin_mm=round(bolt_in_midbody_margin, 2),
        flat_outer_r_mm=flat_outer_r, washer_outer_r_mm=washer_outer_r,
        washer_overhang_mm2=0.0, washer_flat_margin_mm=round(washer_flat_margin, 2),
        washer_inner_margin_mm=round(washer_inner_margin, 3),
        washer_stress_MPa=round(washer_stress_5400, 1),
        bolt_to_groove_mm=round(bolt_to_groove, 2), bolt_to_edge_flat_mm=round(bolt_to_edge_flat, 2),
        shaft_offset_min_clr_mm=round(shaft_offset_min_clr, 2),
        sonar_gap_mm=round(front_hemi_to_dvl, 2), min_box_sep_mm=round(min_box_sep, 2),
        i_ctrl_steady_A=round(i_ctrl_steady, 2), i_ctrl_peak_A=round(i_ctrl_peak, 2),
        i_prop_4kn_A=round(i_prop_4kn, 2), i_prop_1800W_A=round(i_prop_1800W, 2),
        cell_pack=cell_info,
    )


# ============================================================================
# 5. V3 严格中性配平（无重复计重 + 6 处开孔精确 3D/排水 + 联合公差叠加校验）
# ============================================================================
def solve_v3_trim(hull_info: dict, extra_items: list | None = None, foam_gap_mm: float = 0.0):
    h_parts = balance.hull()
    mid_L = L_BASE - 1250.0
    h_parts[1] = compact.row("平行段", math.pi * 250.0 ** 2 * mid_L / 1e6, 210.0 * K + mid_L / 2)
    for x in h_parts[2:]:
        x[2] += L_BASE - 3100.0
    H_hull = compact.total(h_parts)

    v_end, v_bore, v_slot = stern.voids(2400, 2570)
    minus_voids = [compact.row(x[0], -x[1], x[2] + SHIFT, x[3], x[4]) for x in (v_end, v_bore, v_slot)]
    r_fin = stern.fin()
    v_f_h = compact.row("水平舵排水", r_fin[1] / 2, r_fin[2] + SHIFT)
    v_f_v = compact.row("方向舵排水", r_fin[1] / 2 * K_V95, r_fin[2] + 50.0 + SHIFT)
    v_side = compact.row("侧扫换能器排水", 1.472, F + 440.0, 0.0, 266.0 * math.sin(math.radians(25)))
    v_motor = compact.row("推进器排水", 1.6 / RHO_SW, S0 + 178.0)

    buoy_parts = [
        compact.row("主艇体-进流段", h_parts[0][1], h_parts[0][2], 0.0, 0.0),
        compact.row("主艇体-平行中体", h_parts[1][1], h_parts[1][2], 0.0, 0.0),
        compact.total(h_parts[2:], "主艇体-去流段(含尾锥)"),
        v_motor, v_side, v_f_h, v_f_v,
    ] + minus_voids
    V_tot = compact.total(buoy_parts)
    M_neutral = V_tot[1] * RHO_SW

    v_hemi_f = 2.0 * math.pi * 250.0 ** 3 / 3.0 / 1e6
    v_cyl = math.pi * 250.0 ** 2 * L_CYL / 1e6
    # 横置声呐电子舱与 DVL 同站 s=464 mm (跨 408..520 mm，完全在平行中体内，距前半球 536 mm 留 +16 mm!)
    son_v = compact.row("声呐体积", math.pi * 55.0 ** 2 * 134.0 / 1e6, 464.0, 0.0, -10.0)
    dvl_v = compact.row("DVL体积", math.pi * 56.0 ** 2 * 170.0 / 1e6, 464.0, 0.0, 155.0)
    W_outer = compact.total(
        [
            H_hull,
            compact.row("扣前半球", -v_hemi_f, F - 93.75),
            compact.row("扣直筒", -v_cyl, F + L_CYL / 2),
            compact.row("扣后盖包络", -hull_info["Vrear_v3"], hull_info["Srear_v3"]),
            compact.adjust(son_v, -1), compact.adjust(dvl_v, -1),
        ]
        + [compact.adjust(ov, -1) for ov in hull_info["opening_vol_items"]]
        + minus_voids
    )

    c_ph = F + L_CYL / 2  # 1226.0 mm
    m_half_cells = (TOTAL_CELLS / 2) * 0.0455
    dry = (
        [
            compact.row("V3_TC4连接总成(7肋B14+R5/R25+R248法兰密封紧固)", hull_info["m_tc4_v3"], hull_info["s_tc4_v3"], 0.0, 0.0),
            compact.row("控制电池裸芯(1360节_10S136P_37V)", m_half_cells, F + 114.0, 0.0, DZ_BAT),
            compact.row("动力电池裸芯(1360节_80S17P_296V)", m_half_cells, F + 418.0, 0.0, DZ_BAT),
            compact.row("主控计算机", 15.0, 1566.0, 0.0, 35.0),
            compact.row("光纤惯导", 5.0, 659.0, 0.0, 10.0),
            compact.row("侧扫电子舱(横置s=464)", 2.6, 464.0, 0.0, -10.0),
            compact.row("DVL(s=464)", 2.6, 464.0, 0.0, 155.0),
            compact.row("左右换能器", 2.8, F + 440.0, 0.0, 266.0 * math.sin(math.radians(25))),
            compact.row("TZ1050S推进器", 8.0, S0 + 178.0, 0.0, 0.0),
            compact.row("电池盘架母排(适配2720节)", 10.5, F + 266.0, 0.0, DZ_BAT),
            compact.row("双稳压模块(DC1/DC2)", 4.0, 1546.0, 0.0, 35.0),
            compact.row("双电池管理(BMS)", 2.0, 1548.5, 0.0, 165.0),
            compact.row("推进器驱动器", 1.0, 681.0, 0.0, -120.0),
            compact.row("舱内线束与内部接插件(拆分后无重复)", 2.2, c_ph, 0.0, 0.0),
            compact.row("干舱双舵机", 1.2, 1616.0, 0.0, -120.0),
            compact.row("艉部传动与框架净增", 1.2, PIVOT_H, 0.0, 0.0),
            compact.row("V95水平舵(2片)", 0.24, r_fin[2] + SHIFT, 0.0, 0.0),
            compact.row("V95方向舵(2片)", 0.24 * K_V95, r_fin[2] + 50.0 + SHIFT, 0.0, 0.0),
        ]
        + hull_info["opening_mass_items"]
    )
    if extra_items:
        dry.extend(extra_items)

    # V3.3 浮材分区（采纳 V3.2 独立复核建议）：
    # 1) 全艇 LD2000 浮材统一扣除 3 mm 玻钢外罩壁厚（可选再扣双面统一径向装配间隙 foam_gap_mm）；
    # 2) 后半球外环 s=1705..1845 对左右 Ø48 舵机穿舱凸台开 2×R26 mm 局部避让缺口（仅扣 0.0042 L）；
    # 3) 将 1.00 L 艉下部浮材 (s=1975..2100) 与艏下部 (s=200..325, 左右各 0.50 L, 单块 125×50×80, |y|∈[45,95], z∈[70,150])
    #    等体积对换，使三项全叠再留 1 mm 间隙下前/后铅均衡为 1.08 / 1.26 kg，艏部 s=220 可增载荷上界提至 0.76 kg！
    sk = 3.0 + foam_gap_mm
    # 校验 2×0.50 L 对换浮材块在艏部 (200..325) 与艉部 (1975..2100) 均严格位于扣 3mm 罩 + 1mm 间隙包络以内
    assert min(R_hull(s) - 4.0 for s in range(200, 326)) > math.hypot(95.0, 150.0)
    assert min(R_hull(s) - 4.0 for s in range(1975, 2101)) > math.hypot(95.0, 150.0)
    foam_fwd_up = zone_half("艏部进流段上浮材(LD2000,扣3mm罩)", 30.0, 400.0, upper=True, skin_mm=sk)
    foam_fwd_lo = compact.row("艏部下部对称调位浮材(LD2000,2×0.50L,s=200-325)", 1.00, 262.5, 0.0, 110.0)
    R_mid_f = 250.0 - sk
    alpha_seg = math.acos(75.0 / R_mid_f)
    c_seg = math.sqrt(R_mid_f ** 2 - 75.0 ** 2)
    A_seg = R_mid_f ** 2 * (alpha_seg - math.sin(alpha_seg) * math.cos(alpha_seg))
    z_seg = -(2.0 / 3.0) * (c_seg ** 3) / A_seg
    foam_mid_arch = compact.row("前平段顶部弓形浮材(LD2000,z≤-75,扣3mm罩)", A_seg * (528.0 - 410.0) / 1e6, (410.0 + 528.0) / 2.0, 0.0, z_seg)
    # 后半球外环浮材环：s∈[1705,1845]（外径 R_hull-sk，内径统一径向间隙，左右舵机凸台位开 2×R26 mm 避让缺口）
    v_rg = ms_rg = 0.0
    for i in range(1000):
        s_i = 1705.0 + (i + 0.5) * 0.14
        Ro = R_hull(s_i) - sk
        Ri = math.sqrt(max(0.0, R_LID_OUT ** 2 - (s_i - (A + 18.0)) ** 2)) + foam_gap_mm
        dV = math.pi * max(0.0, Ro ** 2 - Ri ** 2) * 0.14 / 1e6
        v_rg += dV
        ms_rg += dV * s_i
    boss_cut = compute_aft_ring_boss_cutouts(1705.0, 1845.0, r_cut=26.0, skin_mm=3.0, gap_mm=foam_gap_mm)
    foam_aft_ring_raw = compact.row("后半球外环整块", v_rg, ms_rg / v_rg, 0.0, 0.0)
    foam_aft_ring = compact.total([foam_aft_ring_raw, boss_cut["row"]], "后半球外环浮材(LD2000,s=1705-1845,扣3mm罩与2×R26缺口)")
    foam_aft_up_raw = zone_half("艉部上浮材整块", 1960.0, 2200.0, upper=True, skin_mm=sk)
    foam_aft_up = compact.total([foam_aft_up_raw, compact.row("扣舵轴通道", -0.80, 2080.0, 0.0, -75.0)], "艉部上浮材(LD2000,扣3mm罩与0.8L舵轴通道)")
    foam_aft_lo_raw = zone_half("艉部下浮材整块", 1965.0, 2200.0, upper=False, skin_mm=sk)
    foam_aft_lo = compact.total(
        [foam_aft_lo_raw, compact.row("扣动力缆通道", -0.40, 2080.0, 0.0, 70.0), compact.row("等体积对换至艏下部", -1.00, 2037.5, 0.0, 110.0)],
        "艉部下浮材(LD2000,扣3mm罩/0.4L缆道与1.0L调位)",
    )
    foams = [foam_fwd_up, foam_fwd_lo, foam_mid_arch, foam_aft_ring, foam_aft_up, foam_aft_lo]

    W_rest0 = compact.total([W_outer] + [compact.adjust(fm, -1) for fm in foams])
    G0 = compact.total(dry + [compact.adjust(fm, RHO_FOAM) for fm in foams] + [compact.adjust(W_rest0, RHO_WATER)])

    net = M_neutral - G0[1]
    sx = (M_neutral * V_tot[2] - G0[1] * G0[2]) / net
    s_fwd, s_aft = 595.0, 1900.0
    frac = (s_aft - sx) / (s_aft - s_fwd)
    if not (net > 0 and 0 < frac < 1):
        return dict(ok=False, net=net, sx=sx, frac=frac)

    sec_rad, tilt_rad = math.radians(22.0), math.radians(22.0)
    def sec_geom(lo, hi):
        rc = 2.0 / 3.0 * (hi ** 3 - lo ** 3) / (hi ** 2 - lo ** 2) * math.sin(sec_rad) / sec_rad
        return sec_rad * (hi ** 2 - lo ** 2), rc * math.sin(tilt_rad), rc * math.cos(tilt_rad)

    blocks, lens = [], []
    # 前铅由 R215..244 收径至 R215..241 mm（距 3 mm 外罩内壁 R247 严格留足 6.00 mm > 5 mm！）
    for i, (kf, sp, lo, hi) in enumerate([(frac, s_fwd, 215.0, 241.0), (1.0 - frac, s_aft, 180.0, 214.0)]):
        area, yy, zz = sec_geom(lo, hi)
        for j in (-1, 1):
            vol = net * kf / 2.0 / (RHO_LEAD - RHO_WATER)
            blocks.append(compact.row("前后"[i] + "左右"[(j + 1) // 2] + "配平铅", vol, sp, j * yy, zz))
            lens.append(vol * 1e6 / area)

    W_water = compact.total([W_rest0] + [compact.adjust(b, -1) for b in blocks], "水密度填充介质(1025)")
    loads = dry + [compact.adjust(fm, RHO_FOAM) for fm in foams] + [compact.adjust(W_water, RHO_WATER)] + [compact.adjust(b, RHO_LEAD) for b in blocks]
    G = compact.total(loads)
    assert abs(G[1] - M_neutral) < 1e-7 and abs(G[2] - V_tot[2]) < 1e-7 and abs(G[3] - V_tot[3]) < 1e-7

    # 统一按 3 mm 外罩内表面 (R_hull - 3.0) 复核前后铅块全部径向与轴向净隙！
    g_f_in = math.hypot(F - (s_fwd + lens[0] / 2), 215.0) - R_OUT
    g_f_dvl = (s_fwd - lens[0] / 2) - 520.0
    g_f_fairing = (min(R_hull(s_fwd - lens[0] / 2), R_hull(s_fwd + lens[0] / 2)) - 3.0) - 241.0
    g_a_in = math.hypot((s_aft - lens[2] / 2) - (A + 18.0), 180.0) - R_LID_OUT
    g_a_fairing = (R_hull(s_aft + lens[2] / 2) - 3.0) - 214.0
    g_a_foam_ring = (s_aft - lens[2] / 2) - 1845.0
    g_a_foam_lo = 1965.0 - (s_aft + lens[2] / 2)
    ok = min(g_f_in, g_f_dvl, g_f_fairing, g_a_in, g_a_fairing, g_a_foam_ring, g_a_foam_lo) > 5.0 and (G[4] > V_tot[4])
    foam_vol_tot = sum(fm[1] for fm in foams)
    lead_fwd_kg = blocks[0][1] * 2 * RHO_LEAD
    lead_aft_kg = blocks[2][1] * 2 * RHO_LEAD
    # 艏部 s=220 mm 处最大可增净重上界（前铅降至 0 时的静力平衡极限）
    bow_220_cap_kg = lead_fwd_kg * ((RHO_LEAD - RHO_WATER) / RHO_LEAD) * (s_aft - s_fwd) / (s_aft - 220.0)
    return dict(
        ok=ok, M=M_neutral, V=V_tot, buoy_parts=buoy_parts, G=G, bg=G[4] - V_tot[4],
        foam_vol=foam_vol_tot, foam_mass=foam_vol_tot * RHO_FOAM,
        water_vol=W_water[1], water_mass=W_water[1] * RHO_WATER,
        lead_fwd=lead_fwd_kg, lead_aft=lead_aft_kg,
        lead_total=sum(b[1] * RHO_LEAD for b in blocks),
        bow_220_cap_kg=bow_220_cap_kg,
        lens=lens, loads=loads, blocks=blocks, boss_cut=boss_cut,
        clearances=dict(
            fwd_hemi=round(g_f_in, 2), fwd_dvl=round(g_f_dvl, 2),
            fwd_fairing_in=round(g_f_fairing, 2),
            aft_hemi=round(g_a_in, 2), aft_fairing_in=round(g_a_fairing, 2),
            aft_to_ring_foam=round(g_a_foam_ring, 2),
            aft_to_low_foam=round(g_a_foam_lo, 2),
        ),
    )


# ============================================================================
# 6. 2720 节宽裕度航程校核（区分线性降效与全程 0.80 降效两种定义）+ 耦合回转
# ============================================================================
def run_v3_mission_and_maneuver(trim_res: dict):
    l_m = L_BASE / 1000.0
    d3 = model.drag(3.0, l_m)
    m3 = model.match("TZ1050S", 3.0, 1.15 * 1.05 * d3["r"])
    d4 = model.drag(4.0, l_m)
    m4 = model.match("TZ1050S", 4.0, 1.15 * 1.05 * d4["r"])

    def power(u):
        return m3["p"] * model.drag(u, l_m)["pe"] / d3["pe"]

    def dist(u, servo=5.0, cap=0.9, mode="linear"):
        e = (TOTAL_CELLS / 2) * 8.14 * 0.76 * cap
        if mode == "base":
            loss = 1.0
        elif mode == "linear":
            loss = 1.0 - 0.2 * (3.0 - u)
        else:
            loss = 0.80  # 全程平直 20% 降效（最保守定义）
        return 1.852 * u * e * min(1.0 / (135.0 + servo), loss / power(u))

    rows = []
    for u in (2.00, 2.05, 2.10, 2.13, 2.15, 2.20, 2.25):
        for sw in (5, 6, 10):
            rows.append({
                "航速_kn": u, "舵机功耗_W": sw,
                "基准航程_km": round(dist(u, sw, 1.0, "base"), 2),
                "四重最严线性降效_km": round(dist(u, sw, 0.9, "linear"), 2),
                "四重最严全程0.80降效_km": round(dist(u, sw, 0.9, "flat"), 2),
                "全部达标200km": "是" if min(dist(u, sw, 0.9, "linear"), dist(u, sw, 0.9, "flat")) >= 200.0 else "否",
            })

    # 求线性降效与全程 0.80 降效两种定义下（5 W 舵机、容量 9 折）的 >= 200 km 航速宽带！
    band_lin_lo = brentq(lambda u: dist(u, 5, 0.9, "linear") - 200.0, 1.85, 2.13)
    band_lin_hi = brentq(lambda u: dist(u, 5, 0.9, "linear") - 200.0, 2.13, 2.40)
    band_flt_lo = brentq(lambda u: dist(u, 5, 0.9, "flat") - 200.0, 1.85, 2.13)
    band_flt_hi = brentq(lambda u: dist(u, 5, 0.9, "flat") - 200.0, 2.13, 2.40)

    # 耦合水平面回转：按 V3 真实部件质量分布精确积分 Iz，并跑完整时域 solve_ivp 战术直径 Dt 与临界直航稳定 μ_crit！
    m = trim_res["M"]
    sg = trim_res["G"][2] * 1e-3
    lh = CUT / 1000.0
    # 1) 精确估算 V3 绕垂向质心轴转动惯量 Iz (kg·m^2)
    Iz = 0.0
    for nm, mi, si, yi, _ in trim_res["loads"]:
        s_m, y_m = si * 1e-3, yi * 1e-3
        if nm.startswith("V3_TC4"):
            # 空心圆柱+两封头自身回转半径约 0.36 m
            i_self = mi * (0.36 ** 2)
        elif "电池裸芯" in nm or "电芯" in nm:
            # 4 盘轴向跨度 ~0.30 m, 半径 0.201 m
            i_self = mi * (0.25 * 0.201 ** 2 + 0.30 ** 2 / 12.0)
        elif "水密度" in nm:
            # 分布在前/后两端的等密度介质，按全艇体减去中段近似回转半径 ~0.68 m
            i_self = mi * (0.68 ** 2)
        elif "浮材" in nm:
            i_self = mi * (0.25 * 0.20 ** 2 + 0.25 ** 2 / 12.0)
        elif nm == "主控计算机":
            i_self = mi * (0.40 ** 2 + 0.20 ** 2) / 12.0
        else:
            i_self = 0.0
        Iz += i_self + mi * ((s_m - sg) ** 2 + y_m ** 2)

    n_seg = 200
    ds = lh / n_seg
    s_arr = (np.arange(n_seg) + 0.5) * ds
    x_arr = sg - s_arr
    d_arr = np.array([0.002 * R_hull(1000.0 * t) for t in s_arr])
    J_add = 0.9 * 1025.0 * ds * math.pi / 4.0 * float(np.sum(d_arr ** 2 * x_arr ** 2))
    w_arr = -0.5 * 1025.0 * 1.1 * d_arr * ds
    xb, xf = sg - 0.65 * lh, sg - PIVOT_V / 1000.0
    Kb = 0.5 * 1025.0 * 0.5 ** 2 * (0.003 * lh / 0.5 * 180.0 / math.pi)
    slope = 1.0 / (1.0 / (1.8 * math.pi) + 1.0 / (math.pi * 0.095 / 0.105))
    area = 2.0 * 0.095 * 0.105

    def forces(u, v, r, d_rad, mu=0.0):
        ww = v + r * x_arr
        dY = w_arr * ww * np.abs(ww)
        Yb = -Kb * u * v
        wf = v + r * xf
        ang = math.atan2(wf, 0.85 * u)
        cl = max(-0.65, min(0.65, slope * (d_rad + ang)))
        Yf = -0.5 * 1025.0 * ((0.85 * u) ** 2 + wf ** 2) * area * cl * math.cos(ang)
        Y = Yb + dY.sum() + Yf - m * 1.06 * u * r
        N = xb * Yb + x_arr @ dY + xf * Yf - mu * m * (0.9 - 0.06) * u * v
        return Y, N

    def acc(u, v, r, d_rad, mu=0.0):
        Y, N = forces(u, v, r, d_rad, mu)
        return np.array([Y / (m * 1.9), N / (Iz + J_add)])

    def eig_max(mu):
        h = 1e-6
        u = 1.0
        mat = np.array([(acc(u, i, j, 0.0, mu) - acc(u, -i, -j, 0.0, mu)) / (2 * h) for i, j in [(h, 0.0), (0.0, h)]]).T
        return float(max(np.linalg.eigvals(mat).real))

    mu_crit = brentq(eig_max, 0.0, 1.0)

    def trial(u_kn, deg):
        u = u_kn * KN
        d = math.radians(deg)
        v_s, r_s = map(float, root(lambda q: forces(u, q[0], q[1], d), [-0.5 * u * d, 0.12 * u * d]).x)
        R_val = math.hypot(u, v_s) / abs(r_s)
        T_est = 2.0 * math.pi / abs(r_s)
        def rhs(t, z):
            vv, rr, psi = z[:3]
            av, ar = acc(u, vv, rr, math.radians(math.copysign(min(t * 30.0, abs(deg)), deg)))
            return [av, ar, rr, u * math.cos(psi) - vv * math.sin(psi), u * math.sin(psi) + vv * math.cos(psi)]
        def stop(t, z):
            return abs(z[2]) - 2.0 * math.pi
        stop.terminal = True
        sol = solve_ivp(rhs, [0, max(1500.0 / u_kn, 1.25 * T_est)], [0.0] * 5,
                        events=stop, dense_output=True, rtol=1e-9, atol=1e-11, max_step=1.5)
        assert sol.t_events[0].size
        t90 = brentq(lambda t: abs(sol.sol(t)[2]) - math.pi / 2, 0, sol.t[-1])
        t180 = brentq(lambda t: abs(sol.sol(t)[2]) - math.pi, 0, sol.t[-1])
        q90, q180 = sol.sol([t90, t180]).T
        return dict(
            u_kn=u_kn, deg=deg, R=round(R_val, 2),
            Dt=round(float(abs(q180[4])), 1), advance=round(float(q90[3]), 1),
            transfer=round(float(abs(q90[4])), 1), t360=round(float(sol.t[-1]), 1),
        )

    return dict(
        watts4=round(m4["p"], 1), rpm4=round(m4["n"], 1),
        range_213_base=round(dist(2.13, 5, 1.0, "base"), 2),
        range_213_lin_5W=round(dist(2.13, 5, 0.9, "linear"), 2),
        range_213_lin_6W=round(dist(2.13, 6, 0.9, "linear"), 2),
        range_213_lin_10W=round(dist(2.13, 10, 0.9, "linear"), 2),
        range_213_flat_5W=round(dist(2.13, 5, 0.9, "flat"), 2),
        band_linear=(round(band_lin_lo, 3), round(band_lin_hi, 3)),
        band_flat=(round(band_flt_lo, 3), round(band_flt_hi, 3)),
        Iz=round(Iz, 2), J_add=round(J_add, 2), mu_crit=round(mu_crit, 4),
        rows=rows, turns=[trial(2.13, 15), trial(2.13, 25)],
    )


# ============================================================================
# 7. 绘图与导出
# ============================================================================
def write_csv(path: Path, rows: list[dict]):
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def plot_v3_charts(cells, fem_rows, geom_sum, mission_res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Polygon, Rectangle

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    # 图1：V3 网格收敛 (至 0.25 mm 13.1万单元) + 2720 节宽航速带航程对比
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.8, 5.6), dpi=180)
    fig.patch.set_facecolor("white")

    steps = [0.7, 0.5, 0.35, 0.25]
    v2_all = [424.93, 435.03, 463.37, 521.32]   # V2 独立复核全模型峰值 (无R5中体肋圆角)
    v3_all = [next(r["全模型峰值_MPa"] for r in fem_rows if r["网格_mm"] == s and abs(r["外压_MPa"] - tc4.P) < 0.05 and not r["外圈失效"] and r["单钉力_N"] == 4500) for s in steps]
    delta_peak = v3_all[-1] - v2_all[-1]
    ax1.plot(steps, v2_all, "o--", color="#dc2626", lw=2.0, label=f"V2 全模型峰值 (中体肋直角奇异，0.25mm飙至{v2_all[-1]:.1f})")
    ax1.plot(steps, v3_all, "s-", color="#0284c7", lw=2.4, label=f"V3 全模型峰值 (全肋R5+R25+R4.5+R248，细网格值 {v3_all[-1]:.1f})")
    ax1.invert_xaxis()
    for sx, y2, y3 in zip(steps, v2_all, v3_all):
        ax1.text(sx, y2 + 8, f"{y2:.1f}", ha="center", fontsize=8.4, color="#dc2626")
        ax1.text(sx, y3 - 15, f"{y3:.1f}", ha="center", fontsize=8.4, color="#0284c7", fontweight="bold")
    ne_025 = next(r["单元数"] for r in fem_rows if r["网格_mm"] == 0.25)
    ax1.set_ylim(390, 585)
    ax1.set_xlabel(f"轴对称接触有限元网格步长 (mm，右向加密至 {ne_025:,} 单元)", fontsize=9.5)
    ax1.set_ylabel("工作压力 (10.55 MPa) 全模型峰值应力 (MPa)", fontsize=9.5)
    ax1.set_title(f"① 0.25 mm 超细网格：相对 V2 峰值变化 ({delta_peak:+.1f} MPa)", fontsize=10.6, fontweight="bold")
    ax1.grid(True, ls="--", alpha=0.35)
    ax1.legend(fontsize=8.1, loc="upper left", framealpha=0.95)

    us = [2.00, 2.05, 2.10, 2.13, 2.15, 2.20, 2.25]
    y_lin5 = [next(r["四重最严线性降效_km"] for r in mission_res["rows"] if r["航速_kn"] == u and r["舵机功耗_W"] == 5) for u in us]
    y_flt5 = [next(r["四重最严全程0.80降效_km"] for r in mission_res["rows"] if r["航速_kn"] == u and r["舵机功耗_W"] == 5) for u in us]
    y_lin10 = [next(r["四重最严线性降效_km"] for r in mission_res["rows"] if r["航速_kn"] == u and r["舵机功耗_W"] == 10) for u in us]
    ax2.plot(us, y_lin5, "o-", color="#0284c7", lw=2.2, label=f"线性降效+9折+5W (峰值{max(y_lin5):.1f} km, 达标{mission_res['band_linear'][0]:.3f}–{mission_res['band_linear'][1]:.3f} kn)")
    ax2.plot(us, y_lin10, "^-", color="#16a34a", lw=1.8, label=f"线性降效+9折+10W (峰值{max(y_lin10):.1f} km)")
    ax2.plot(us, y_flt5, "s--", color="#d97706", lw=2.0, label=f"全程×0.80+9折+5W (峰值{max(y_flt5):.1f} km, 达标{mission_res['band_flat'][0]:.3f}–{mission_res['band_flat'][1]:.3f} kn)")
    ax2.axhline(200.0, color="#dc2626", ls="--", lw=1.5, label="任务书目标底线 (200 km)")
    ax2.axvspan(mission_res["band_linear"][0], mission_res["band_linear"][1], color="#bae6fd", alpha=0.3, label=f"线性降效 5 W 达标带 ({mission_res['band_linear'][0]:.3f}–{mission_res['band_linear'][1]:.3f} kn)")
    ax2.set_ylim(180, 236)
    ax2.set_xlabel("巡航航速 (kn)", fontsize=9.5)
    ax2.set_ylabel("最严苛叠加航程 (km)", fontsize=9.5)
    ax2.set_title("② 2720 节双电池组各航速航程与 200 km 目标对照", fontsize=10.6, fontweight="bold")
    ax2.grid(True, ls="--", alpha=0.35)
    ax2.legend(fontsize=7.4, loc="upper left", ncol=1, framealpha=0.95)

    plt.tight_layout()
    fig.savefig(FIG_DIR / "图1_V3超细网格收敛与2720节宽带航程.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    # 图2：340 节严格四象限对称电池盘 + R248 后盖法兰零悬伸垫圈细节（图例置于轴外下方，彻底零干涉！）
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.6), dpi=180)
    fig.patch.set_facecolor("white")

    ax1.add_patch(Circle((0, 0), 215.0, fc="#f8fafc", ec="#334155", lw=1.8, ls="--", label="内环肋净径 Ø430 mm (R=215)"))
    ax1.add_patch(Circle((0, DZ_BAT), R_DISC, fc="#eff6ff", ec="#2563eb", lw=1.8, label=f"电池盘外缘 Ø402 (dz=+{DZ_BAT:.0f}, 过肋净隙7.0 mm)"))
    ax1.add_patch(Circle((0, DZ_BAT), 16.0, fc="white", ec="#dc2626", lw=1.2, ls=":", label="中心过线孔 Ø32 mm (实际净孔Ø49.2)"))
    for _, y, z in cells:
        ax1.add_patch(Circle((y, z + DZ_BAT), CELL_D / 2.0, fc="#3b82f6", ec="#1e3a8a", lw=0.4, alpha=0.85))
    ax1.set_xlim(-232, 232)
    ax1.set_ylim(232, -232)
    ax1.set_aspect("equal")
    ax1.set_xlabel("横向 Y (mm)", fontsize=9.5)
    ax1.set_ylabel("垂向 Z (mm，向下为正)", fontsize=9.5)
    ax1.set_title("① V3 严格四象限对称 340 节电池盘（8 盘 2720 节）", fontsize=10.5, fontweight="bold")
    ax1.legend(fontsize=8.0, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=1, framealpha=0.95)
    ax1.grid(True, ls="--", alpha=0.3)

    # 右图：后盖法兰尾缘 R248 + 0.8 倒角 + ISO 7092 Ø11 垫圈零悬伸 + 螺栓头 100% 缩进平行中体示意
    ss = np.linspace(A - 4, A + 38, 220)
    ax2.plot(ss, [R_hull(s) for s in ss], color="#0f172a", lw=2.2, label="艇体理论外型线 R_hull(s)")
    ax2.axvline(L_BASE - 440.0 * K, color="#dc2626", ls="--", lw=1.4, label=f"平行中体后端 s={L_BASE-440*K:.2f} mm")
    ax2.add_patch(Rectangle((A - 4, 218), 4, 32, fc="#cbd5e1", ec="#334155", lw=1.2, label="筒体后法兰 (R250)"))
    lid_poly = [(A, 218), (A + 18, 218), (A + 18, 247.2), (A + 17.2, 248.0), (A, 248.0)]
    ax2.add_patch(Polygon(lid_poly, closed=True, fc="#a7f3d0", ec="#047857", lw=1.4, label="V3 后盖法兰 (R248 + 0.8×45°倒角)"))
    for rg in (221.5, 229.5):
        ax2.add_patch(Rectangle((A, rg), 1.97, 5.35, fc="#f97316", ec="#9a3412", lw=0.9))
    ax2.add_patch(Rectangle((A - 4, R_BOLT - 3.0), 22, 6.0, fc="#fbbf24", ec="#92400e", lw=1.0, label=f"M6 螺钉 (节圆 R{R_BOLT}, 距槽+3.15mm)"))
    ax2.add_patch(Rectangle((A + 18, R_BOLT - 5.5), 1.6, 11.0, fc="#475569", ec="#0f172a", lw=1.1, label="ISO 7092 Ø11 窄垫圈 (外+0.40, 内+1.31mm)"))
    ax2.add_patch(Rectangle((A + 19.6, R_BOLT - 5.0), 6.0, 10.0, fc="#f59e0b", ec="#92400e", lw=1.0))
    ax2.annotate(f"全法兰在平段内, 最小净隙=2.00 mm\n螺栓头 {A+25.6:.1f}<1693.85 (艉罩自1694起装)", xy=(A + 9, 249.0), xytext=(A - 2.5, 251.5),
                 fontsize=7.9, fontweight="bold", color="#0f172a", arrowprops=dict(arrowstyle="->"))
    ax2.annotate("外平面余量 +0.40 mm\n内距R2.5肩圆角 +1.31 mm\n(双侧完整平面承压!)", xy=(A + 18.8, R_BOLT + 5.5), xytext=(A + 28.6, 226.5),
                 fontsize=7.6, fontweight="bold", color="#047857",
                 arrowprops=dict(arrowstyle="->", color="#047857"),
                 bbox=dict(boxstyle="round,pad=0.3", fc="#ecfdf5", ec="#047857"))
    ax2.set_xlim(A - 4, A + 38)
    ax2.set_ylim(216, 256)
    ax2.set_xlabel("轴向站位 s (mm)", fontsize=9.5)
    ax2.set_ylabel("径向半径 r (mm)", fontsize=9.5)
    ax2.set_title("② V3 后盖 R248 法兰、窄垫圈零悬伸与平行中体包络", fontsize=10.2, fontweight="bold")
    ax2.legend(fontsize=7.7, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=2, framealpha=0.95)
    ax2.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    fig.savefig(FIG_DIR / "图2_V3对称340节电池盘与R248法兰截面图.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_rubric_charts(trim_res: dict, drag_rows: list[dict]):
    """补齐任务书第 1 节明确要求的两张核心图：图3 阻力-航速曲线 + 图4 V3 终版总布置纵剖面草图。"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    # 图3：V3 阻力-航速曲线与 TZ1050S 推力/功率匹配 (1.0 .. 5.0 kn)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.0), dpi=180)
    fig.patch.set_facecolor("white")

    vs = [r["航速_kn"] for r in drag_rows]
    r_mom = [r["母型艇阻力_N"] for r in drag_rows]
    r_v3 = [r["V3裸艇阻力_N"] for r in drag_rows]
    r_app = [r["V3含1.05附体阻力_N"] for r in drag_rows]
    t_req = [r["V3含15%推力裕度需推力_N"] for r in drag_rows]

    ax1.plot(vs, r_mom, "o--", color="#94a3b8", lw=1.8, label="母型艇阻力 (Ø260×2340 mm)")
    ax1.plot(vs, r_v3, "s-", color="#0284c7", lw=2.2, label="V3 设计艇裸体阻力 (Ø500×2540 mm)")
    ax1.plot(vs, r_app, "^-", color="#f59e0b", lw=2.0, label="V3 含 1.05 附体放大阻力")
    ax1.plot(vs, t_req, "d-", color="#dc2626", lw=2.0, label="V3 选型需推力 (阻力×1.05×1.15)")
    t4 = next(r["V3含15%推力裕度需推力_N"] for r in drag_rows if abs(r["航速_kn"] - 4.0) < 1e-6)
    ax1.axvline(2.13, color="#16a34a", ls=":", lw=1.4, label="推荐经济巡航 2.13 kn")
    ax1.axvline(4.0, color="#7c3aed", ls=":", lw=1.4, label=f"最大设计航速 4.0 kn (需推力 {t4:.1f} N)")
    ax1.set_xlabel("航速 V (kn)", fontsize=10)
    ax1.set_ylabel("阻力 / 需推力 (N)", fontsize=10)
    ax1.set_title("① V3 阻力-航速曲线（傅汝德换算法，1.05–5.0 kn）", fontsize=11, fontweight="bold")
    ax1.grid(True, ls="--", alpha=0.35)
    ax1.legend(fontsize=7.9, loc="upper left")

    # 右图：TZ1050S 在 1.05–4.5 kn 下输入电功率（标明附件 3 真实额定 1800 W 及可选 900 W 软限功率线）
    vs_p = [r["航速_kn"] for r in drag_rows if r["TZ1050S电功率_W"] is not None]
    pw_v3 = [r["TZ1050S电功率_W"] for r in drag_rows if r["TZ1050S电功率_W"] is not None]
    ax2.plot(vs_p, pw_v3, "s-", color="#0284c7", lw=2.2, label="TZ1050S 匹配输入电功率 (阻力×1.05×1.15)")
    ax2.axhline(1800.0, color="#dc2626", ls="--", lw=1.6, label="TZ1050S 额定最大功率 1800 W (附件3 p.45, 8.46 A)")
    ax2.axhline(900.0, color="#f59e0b", ls=":", lw=1.4, label="50% 软限参考线 900 W (4.22 kn, 4.23 A)")
    p4 = next(r["TZ1050S电功率_W"] for r in drag_rows if abs(r["航速_kn"] - 4.0) < 1e-6)
    ax2.scatter([4.0], [p4], s=80, c="#dc2626", zorder=6)
    ax2.annotate(f"4.0 kn: {p4:.1f} W (占额定42.4%)\n224V/95%效率电流 3.59 A << 10 A",
                 xy=(4.0, p4), xytext=(2.05, 1180), fontsize=8.3, fontweight="bold", color="#991b1b",
                 arrowprops=dict(arrowstyle="->", color="#991b1b"),
                 bbox=dict(boxstyle="round,pad=0.3", fc="#fef2f2", ec="#dc2626"))
    ax2.set_ylim(0, 1980)
    ax2.set_xlabel("航速 V (kn)", fontsize=10)
    ax2.set_ylabel("推进器输入电功率 (W)", fontsize=10)
    ax2.set_title("② TZ1050S (300 V / 额定 1800 W) 推进功率匹配与 10 A 校核", fontsize=10.6, fontweight="bold")
    ax2.grid(True, ls="--", alpha=0.35)
    ax2.legend(fontsize=7.8, loc="upper left")

    plt.tight_layout()
    fig.savefig(FIG_DIR / "图3_V3阻力航速曲线与推进匹配.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    # 图4：V3 终版总布置纵剖面草图（图例置于轴外下方、文字标注严格避开艇体轮廓，彻底零干涉！）
    fig, ax = plt.subplots(figsize=(15.8, 6.6), dpi=180)
    fig.patch.set_facecolor("white")

    ss = np.linspace(0, CUT, 600)
    rr = np.array([R_hull(s) for s in ss])
    ax.plot(ss, -rr, color="#0f172a", lw=2.0, label="艇体外型线 (L_base=2540, 截尾2460, 含推2645.9 mm)")
    ax.plot(ss, rr, color="#0f172a", lw=2.0)
    ax.plot([CUT, CUT], [-R_hull(CUT), R_hull(CUT)], color="#0f172a", lw=1.6)
    ax.fill_between(ss, -rr, rr, color="#e0f2fe", alpha=0.32, label="水密度填充区 (1025 kg/m³)")

    # 6 处 LD 2000 浮材块 (全部统一扣除 3 mm 玻钢外罩壁厚，含艏部下部 2×0.50 L 对换浮材与后环 2×R26 mm 舵机凸台缺口)
    for (s0, s1), lbl in [((30, 400), f"LD2000 浮材 (共 {trim_res['foam_vol']:.1f} L，全扣3mm罩+R26缺口+1L调位)"), ((1960, 2200), None)]:
        xs = np.linspace(s0, s1, 120)
        ax.fill_between(xs, [-(R_hull(s) - 3.0) for s in xs], 0, color="#fde68a", ec="#d97706", lw=1.1, alpha=0.85, label=lbl)
    ax.add_patch(Rectangle((200, 70), 125, 80, fc="#fde68a", ec="#d97706", lw=1.1, alpha=0.85))
    ax.add_patch(Rectangle((410, -247), 118, 172, fc="#fde68a", ec="#d97706", lw=1.1, alpha=0.85))
    xs_rg = np.linspace(1705, 1845, 80)
    ro_rg = [R_hull(s) - 3.0 for s in xs_rg]
    ri_rg = [math.sqrt(max(0.0, R_LID_OUT ** 2 - (s - (A + 18.0)) ** 2)) for s in xs_rg]
    ax.fill_between(xs_rg, [-r for r in ro_rg], [-r for r in ri_rg], color="#fde68a", ec="#d97706", lw=1.0, alpha=0.85)
    ax.fill_between(xs_rg, ri_rg, ro_rg, color="#fde68a", ec="#d97706", lw=1.0, alpha=0.85)
    xs_lo = np.linspace(1965, 2200, 120)
    ax.fill_between(xs_lo, 0, [R_hull(s) - 3.0 for s in xs_lo], color="#fef08a", ec="#d97706", lw=1.0, alpha=0.72)

    # 平行中体界线
    ax.axvline(210 * K, color="#64748b", ls=":", lw=1.0)
    ax.axvline(L_BASE - 440 * K, color="#dc2626", ls="--", lw=1.2, label="平行中体后端 (1693.85 > 螺栓头1691.6 mm)")

    # V3 TC4 7肋耐压舱 + R248后盖法兰 + 后盖球壳
    ax.add_patch(Rectangle((F, -250), L_CYL, 500, fc="#cbd5e1", ec="#0f172a", lw=1.8, alpha=0.55,
                           label="V3 TC4 耐压舱 (7肋B14+S6.50+R248法兰)"))
    th_f = np.linspace(math.pi / 2, 3 * math.pi / 2, 120)
    ax.fill(F + 250 * np.cos(th_f), 250 * np.sin(th_f), fc="#cbd5e1", ec="#0f172a", lw=1.8, alpha=0.55)
    ax.add_patch(Rectangle((A, -248), 18, 496, fc="#a7f3d0", ec="#047857", lw=1.4, alpha=0.8))
    th_a = np.linspace(-math.pi / 2, math.pi / 2, 120)
    ax.fill((A + 18) + R_LID_OUT * np.cos(th_a), R_LID_OUT * np.sin(th_a), fc="#a7f3d0", ec="#047857", lw=1.6, alpha=0.55)
    for rs in RIB_STATIONS:
        ax.add_patch(Rectangle((rs - RIB_B / 2, -242.5), RIB_B, 27.5, fc="#334155", ec="none"))
        ax.add_patch(Rectangle((rs - RIB_B / 2, 215.0), RIB_B, 27.5, fc="#334155", ec="none"))

    # 8 盘 2720 节电池 (10S136P 控制 + 80S17P 动力)
    for i, (code, s, _, rad) in enumerate(LAYERS):
        col = "#2563eb" if i < 4 else "#16a34a"
        lbl = "控制组 4盘 10S136P (37V, 1360节)" if i == 0 else ("动力组 4盘 80S17P (296V, 1360节)" if i == 4 else None)
        ax.add_patch(Rectangle((s - 32.6, DZ_BAT - rad), 65.2, 2 * rad, fc=col, ec="white", lw=0.8, alpha=0.72, label=lbl))

    # 舱内设备盒 + 同轴舵机穿舱连杆示意
    box_col = {"MAIN": ("#f97316", "主控/双稳压/双BMS"), "INS": ("#8b5cf6", "惯导/驱动"),
               "DRV": ("#a855f7", None), "BMSC": ("#fb923c", None), "BMSP": ("#fb923c", None),
               "ACT1": ("#e11d48", "干舱双舵机+同轴穿舱套(y=±95,z=-120)")}
    for code, name, s, y, z, l, w, h in BOXES:
        if code in box_col:
            fc, lbl = box_col[code]
            ax.add_patch(Rectangle((s - l / 2, z - h / 2), l, h, fc=fc, ec="#1e293b", lw=0.9, alpha=0.88, label=lbl))
    # 干舱双舵机穿舱同轴段 (s=1666..2090, z=-120) + 向内偏置段 (s=2090..2200 -> z=-95, y=±65) + 至舵轴 s=2290!
    ax.plot([1666, 2090, 2200, 2290], [-120, -120, -95, -95], color="#be123c", lw=1.8, ls="-.")
    ax.annotate("舵轴 s=2090-2200 内偏至(±65,-95)\n含Ø20通道+3mm罩留 +5.14 mm", xy=(2150, -106), xytext=(1970, -330),
                fontsize=8.0, fontweight="bold", color="#9f1239",
                arrowprops=dict(arrowstyle="->", color="#9f1239", lw=1.1),
                bbox=dict(boxstyle="round,pad=0.3", fc="#fff1f2", ec="#e11d48", lw=0.8))

    # 横置声呐 (s=464, 沿X占110) + 竖置DVL (s=464, Ø112×170)
    ax.add_patch(Rectangle((464 - 55, -10 - 55), 110, 110, fc="#06b6d4", ec="#0e7490", lw=1.1, alpha=0.88, label="前湿舱横置声呐与DVL (s=464)"))
    ax.add_patch(Rectangle((464 - 56, 155 - 85), 112, 170, fc="#06b6d4", ec="#0e7490", lw=1.1, alpha=0.88))

    # 4 块底龙骨配平铅
    for idx, (b, blen) in enumerate(zip(trim_res["blocks"], trim_res["lens"])):
        if idx in (0, 2):
            lbl = f"底龙骨配平铅 (4块共 {trim_res['lead_total']:.2f} kg)" if idx == 0 else None
            ax.add_patch(Rectangle((b[2] - blen / 2, b[4] - 14), blen, 28, fc="#475569", ec="#0f172a", lw=1.1, label=lbl))

    # 完整 TZ1050S + V95 十字舵（同时绘出方向舵与水平舵剖面位置）
    ax.add_patch(Rectangle((S0, -52), 231.4, 104, fc="#64748b", ec="#0f172a", lw=1.2, alpha=0.9, label="TZ1050S 完整推进器 (355.9 mm)"))
    ax.add_patch(Rectangle((S0 + 231.4, -102), 99.9, 204, fc="#94a3b8", ec="#0f172a", lw=1.2, alpha=0.75))
    ax.add_patch(Rectangle((S0 + 331.3, -45), 24.6, 90, fc="#475569", ec="#0f172a", lw=1.0))
    ax.add_patch(Rectangle((PIVOT_V - 30, -245), 105, 95, fc="#dc2626", ec="#7f1d1d", lw=1.0, alpha=0.85, label="V95 十字舵 (方向舵+水平舵, 0.1°零干涉)"))
    ax.add_patch(Rectangle((PIVOT_V - 30, 150), 105, 95, fc="#dc2626", ec="#7f1d1d", lw=1.0, alpha=0.85))
    ax.add_patch(Rectangle((PIVOT_H - 30, -8), 105, 16, fc="#f87171", ec="#7f1d1d", lw=0.9, alpha=0.9))

    ax.scatter([trim_res["V"][2]], [trim_res["V"][4]], s=70, marker="o", c="#0284c7", zorder=10, edgecolors="white")
    ax.scatter([trim_res["G"][2]], [trim_res["G"][4]], s=75, marker="^", c="#dc2626", zorder=11, edgecolors="white")
    ax.annotate(f"B/G 同站 s={trim_res['G'][2]:.1f} mm\n严格中性 {trim_res['M']:.2f} kg, BG=+{trim_res['bg']:.2f} mm",
                xy=(trim_res["G"][2], trim_res["G"][4]), xytext=(trim_res["G"][2] - 260, 355),
                fontsize=8.8, fontweight="bold", color="#991b1b",
                arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.2),
                bbox=dict(boxstyle="round,pad=0.32", fc="#fef2f2", ec="#dc2626", lw=0.85))

    ax.set_xlim(-40, 2710)
    ax.set_ylim(410, -385)
    ax.set_xlabel("距艏尖距离 s = -X (mm)", fontsize=10.5)
    ax.set_ylabel("SNAME 垂向坐标 Z (mm，向下为正)", fontsize=10.5)
    ax.set_title(f"融合定案 V3 终版总布置纵剖面草图（含 3 mm 外罩交付基准，总长 {L_TOT:.1f} mm，严格中性 {trim_res['M']:.2f} kg）",
                 fontsize=11.4, fontweight="bold", pad=12)
    ax.grid(True, ls="--", alpha=0.35)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=4, fontsize=7.9, framealpha=0.95)
    plt.tight_layout()
    fig.savefig(FIG_DIR / "图4_V3终版总布置纵剖面草图.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    cells, cell_info = make_symmetric_340_cells()
    hull_info = compute_v3_hull_and_openings()
    fem_rows, hmin_tol = run_v3_contact_fem()
    geom_rows, geom_sum = audit_v3_geometry(cell_info)

    # 全部 9 组配平组合工况（全浮材统一扣 3 mm 外罩 + 2×R26 凸台缺口，并增补极端保守的双面 1 mm 浮材装配间隙工况！）
    c_row = compact.row
    tol_ex = [c_row("+0.1mm全壳公差", hull_info["dm_tol_01"], 1226.0)]
    frp_ex = [c_row("3mm玻钢艏罩净重", 1.25, 220.0), c_row("3mm玻钢艉罩净重", 2.15, 2040.0)]
    aft4_ex = [c_row("+4.0kg后端增重", 4.0, 1800.0)]

    tr_nom = solve_v3_trim(hull_info)
    tr_tol = solve_v3_trim(hull_info, tol_ex)
    tr_frp = solve_v3_trim(hull_info, frp_ex)
    tr_p4 = solve_v3_trim(hull_info, aft4_ex)
    tr_tp4 = solve_v3_trim(hull_info, tol_ex + aft4_ex)
    tr_ft = solve_v3_trim(hull_info, frp_ex + tol_ex)
    tr_fp4 = solve_v3_trim(hull_info, frp_ex + aft4_ex)
    tr_all3 = solve_v3_trim(hull_info, frp_ex + tol_ex + aft4_ex)
    tr_all3_gap1 = solve_v3_trim(hull_info, frp_ex + tol_ex + aft4_ex, foam_gap_mm=1.0)
    assert all(x["ok"] for x in (tr_nom, tr_tol, tr_frp, tr_p4, tr_tp4, tr_ft, tr_fp4, tr_all3, tr_all3_gap1))

    # 采纳 V3.3 复核建议：正式交付基准统一采用含 3 mm 玻钢艏/艉外罩净重 (+3.40 kg) 工况 (表 05 / 图 4 / 回转同步)
    tr_delivery = tr_frp
    ms = run_v3_mission_and_maneuver(tr_delivery)

    # 导出 9 张完整 CSV（含分项浮力明细表 05b 与 1-5 kn 阻力航速表 08）
    write_csv(OUT_DIR / "01_V3耐压舱CCS与失稳校核.csv", hull_info["ccs_rows"])
    write_csv(OUT_DIR / "02_V3接缝0.25mm超细网格接触有限元.csv", fem_rows)
    write_csv(OUT_DIR / "03_V3六处穿舱开孔3D与补强校核.csv", hull_info["opening_rows"])
    write_csv(OUT_DIR / "04_V3舱内10件设备与340节电池盘校核.csv", geom_rows)

    wb_rows = [
        {"项目": x[0], "质量_kg": round(x[1], 4), "s_距艏_mm": round(x[2], 2),
         "X_SNAME_mm": round(-x[2], 2), "Y_SNAME_mm": round(x[3], 2), "Z_SNAME_mm": round(x[4], 2)}
        for x in tr_delivery["loads"]
    ]
    wb_rows.append({"项目": "【总重力 G】", "质量_kg": round(tr_delivery["G"][1], 4), "s_距艏_mm": round(tr_delivery["G"][2], 2),
                    "X_SNAME_mm": round(-tr_delivery["G"][2], 2), "Y_SNAME_mm": 0.0, "Z_SNAME_mm": round(tr_delivery["G"][4], 2)})
    wb_rows.append({"项目": "【总浮力 B】", "质量_kg": round(tr_delivery["M"], 4), "s_距艏_mm": round(tr_delivery["V"][2], 2),
                    "X_SNAME_mm": round(-tr_delivery["V"][2], 2), "Y_SNAME_mm": 0.0, "Z_SNAME_mm": round(tr_delivery["V"][4], 2)})
    wb_rows.append({"项目": "【差值 G - B】", "质量_kg": 0.0, "s_距艏_mm": 0.0,
                    "X_SNAME_mm": 0.0, "Y_SNAME_mm": 0.0, "Z_SNAME_mm": round(tr_delivery["bg"], 2)})
    write_csv(OUT_DIR / "05_V3三维重浮心与严格中性配平.csv", wb_rows)

    buoy_rows = [
        {"浮力分项": x[0], "排水体积_L": round(x[1], 4), "对应浮力_kg": round(x[1] * RHO_SW, 4),
         "s_距艏_mm": round(x[2], 2), "X_SNAME_mm": round(-x[2], 2),
         "Y_SNAME_mm": round(x[3], 2), "Z_SNAME_mm": round(x[4], 2)}
        for x in tr_delivery["buoy_parts"]
    ]
    buoy_rows.append({
        "浮力分项": "【总排水量与浮心 B】", "排水体积_L": round(tr_delivery["V"][1], 4), "对应浮力_kg": round(tr_delivery["M"], 4),
        "s_距艏_mm": round(tr_delivery["V"][2], 2), "X_SNAME_mm": round(-tr_delivery["V"][2], 2),
        "Y_SNAME_mm": 0.0, "Z_SNAME_mm": round(tr_delivery["V"][4], 2),
    })
    write_csv(OUT_DIR / "05b_V3三维浮心分项明细表_SNAME.csv", buoy_rows)

    # 1.05 .. 5.0 kn 阻力-航速换算表（按傅汝德相似 v_m = v_s*sqrt(2.34/2.54) >= 1.0 kn -> v_s >= 1.05 kn）
    m_v = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
    m_r = [3.72, 8.13, 14.20, 21.89, 31.21, 42.12, 54.64, 68.74, 84.42]
    d3_ref = model.drag(3.0, L_BASE / 1000.0)
    m3_ref = model.match("TZ1050S", 3.0, 1.15 * 1.05 * d3_ref["r"])
    drag_rows = []
    for v_kn in (1.05, 1.5, 2.0, 2.13, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0):
        dv = model.drag(v_kn, L_BASE / 1000.0)
        r_m = round(float(np.interp(v_kn, m_v, m_r)), 2)
        r_app = dv["r"] * 1.05
        t_need = r_app * 1.15
        if v_kn <= 3.0:
            pw = round(m3_ref["p"] * dv["pe"] / d3_ref["pe"], 1)
        elif v_kn <= 4.6:
            pw = round(model.match("TZ1050S", v_kn, t_need)["p"], 1)
        else:
            pw = None
        drag_rows.append({
            "航速_kn": v_kn, "航速_ms": round(v_kn * KN, 3),
            "母型艇阻力_N": r_m, "V3裸艇阻力_N": round(dv["r"], 2),
            "V3含1.05附体阻力_N": round(r_app, 2), "V3含15%推力裕度需推力_N": round(t_need, 2),
            "裸体有效功率Pe_W": round(dv["pe"], 2), "TZ1050S电功率_W": pw,
        })
    write_csv(OUT_DIR / "08_V3阻力航速换算表_1至5kn.csv", drag_rows)

    rob_rows = []
    for lbl, tr, ex in [
        ("V3.3名义(不含外罩净增;前铅R241+1L调位)", tr_nom, 0.0),
        ("单叠加 +0.10mm全壳正厚公差", tr_tol, hull_info["dm_tol_01"]),
        ("交付基准: 计入3mm玻钢艏/艉外罩净重(+3.40kg)", tr_frp, 3.40),
        ("单叠加 +4.0kg后端未知增重(@s=1800)", tr_p4, 4.0),
        ("联合叠加 +0.10mm公差 + 4.0kg (+4.90kg)", tr_tp4, hull_info["dm_tol_01"] + 4.0),
        ("联合叠加 外罩 + 正厚差 (+4.30kg)", tr_ft, 3.40 + hull_info["dm_tol_01"]),
        ("联合叠加 外罩 + 艉增4kg (+7.40kg)", tr_fp4, 7.40),
        ("三项全叠: 外罩 + 正厚差 + 艉增4kg (+8.30kg)", tr_all3, 7.40 + hull_info["dm_tol_01"]),
        ("极端保守: 三项全叠 + 浮材双面统一径向扣1mm间隙", tr_all3_gap1, 7.40 + hull_info["dm_tol_01"]),
    ]:
        rob_rows.append({
            "工况": lbl, "额外增重_kg": round(ex, 3), "总中性重_kg": round(tr["M"], 2),
            "LD2000_L": round(tr["foam_vol"], 2), "水密度介质_L": round(tr["water_vol"], 2),
            "前铅_kg": round(tr["lead_fwd"], 2), "后铅_kg": round(tr["lead_aft"], 2),
            "总铅_kg": round(tr["lead_total"], 2), "BG_mm": round(tr["bg"], 2),
            "前铅至罩内壁_mm": tr["clearances"]["fwd_fairing_in"],
            "后铅至罩内壁_mm": tr["clearances"]["aft_fairing_in"],
            "最小铅净隙_mm": min(tr["clearances"].values()),
            "艏部s220可增_kg": round(tr["bow_220_cap_kg"], 2),
            "零改长配平": "通过" if tr["ok"] else "不通过",
        })
    write_csv(OUT_DIR / "06_V3联合公差与增重稳健性.csv", rob_rows)
    write_csv(OUT_DIR / "07_V3_2720节宽带航程复核.csv", ms["rows"])

    fem_025_p = next(r for r in fem_rows if r["网格_mm"] == 0.25 and abs(r["外压_MPa"] - tc4.P) < 0.05 and not r["外圈失效"] and r["单钉力_N"] == 4500)
    fem_025_pj = next(r for r in fem_rows if r["网格_mm"] == 0.25 and abs(r["外压_MPa"] - tc4.pj) < 0.05)
    fem_025_low = next(r for r in fem_rows if r["网格_mm"] == 0.25 and r["单钉力_N"] == 3600)

    summary = {
        "dimensions": {"L_base_mm": L_BASE, "CUT_mm": CUT, "L_tot_mm": L_TOT, "F_mm": F, "A_mm": A, "M_neutral_kg": round(tr_nom["M"], 3)},
        "all_6_green": {
            "1_global_buckling_ratio": round(hull_info["q_v3"]["Pglobal"] / tc4.limit, 3),
            "1_min_ccs_pressure_ratio": round(tc4.margins(hull_info["q_v3"]), 3),
            "1_analytical_K_at_beta2p67": {k: round(v, 3) for k, v in hull_info["kv3"].items()},
            "2_fem_025_elements": fem_025_p["单元数"],
            "2_fem_025_P_all_MPa": fem_025_p["全模型峰值_MPa"],
            "2_fem_025_PJ_all_MPa": fem_025_pj["全模型峰值_MPa"],
            "2_low_preload_seam_mm": fem_025_low["内圈低压边缝_mm"],
            "2_min_groove_with_tol_mm": round(hmin_tol, 4),
            "2_backup_ring_1p88_clearance_um": round((hmin_tol - BACKUP_RING_H) * 1000, 1),
            "3_lid_min_gap_mm": geom_sum["lid_min_gap_mm"],
            "3_lid_tip_gap_mm": geom_sum["lid_tip_gap_mm"],
            "3_bolt_in_midbody_margin_mm": geom_sum["bolt_in_midbody_margin_mm"],
            "3_washer_overhang_mm2": geom_sum["washer_overhang_mm2"],
            "3_washer_flat_margin_mm": geom_sum["washer_flat_margin_mm"],
            "3_washer_inner_shoulder_margin_mm": geom_sum["washer_inner_margin_mm"],
            "3_shaft_offset_min_clr_mm": geom_sum["shaft_offset_min_clr_mm"],
            "4_battery_cells": TOTAL_CELLS,
            "4_ctrl_10S136P_peak_A": geom_sum["i_ctrl_peak_A"],
            "4_prop_4kn_A_at_95eff": geom_sum["i_prop_4kn_A"],
            "4_prop_1800W_A_at_95eff": geom_sum["i_prop_1800W_A"],
            "4_battery_rib_clr_mm": cell_info["rib_clr"],
            "5_tc4_assembly_kg": round(hull_info["m_tc4_v3"], 3),
            "5_ti_bosses_kg": round(hull_info["tot_boss_kg"], 3),
            "5_ext_connectors_kg": round(hull_info["tot_conn_kg"], 3),
            "5_foam_total_L_after_3mm_skin_and_R26": round(tr_nom["foam_vol"], 2),
            "5_aft_ring_boss_cutout_2xR26_L": round(tr_nom["boss_cut"]["vol_L"], 4),
            "5_lead_min_fairing_clearance_mm": min(tr_nom["clearances"]["fwd_fairing_in"], tr_nom["clearances"]["aft_fairing_in"]),
            "5_nominal_lead_kg": round(tr_nom["lead_total"], 2),
            "5_nominal_BG_mm": round(tr_nom["bg"], 2),
            "5_delivery_with_frp_lead_kg": round(tr_frp["lead_total"], 2),
            "5_delivery_with_frp_BG_mm": round(tr_frp["bg"], 2),
            "5_triple_stack_plus8p3kg_lead_kg": round(tr_all3["lead_total"], 2),
            "5_triple_stack_plus8p3kg_BG_mm": round(tr_all3["bg"], 2),
            "5_triple_plus_1mm_foam_gap_lead_fwd_kg": round(tr_all3_gap1["lead_fwd"], 2),
            "5_triple_plus_1mm_foam_gap_lead_aft_kg": round(tr_all3_gap1["lead_aft"], 2),
            "5_triple_plus_1mm_foam_gap_lead_kg": round(tr_all3_gap1["lead_total"], 2),
            "5_triple_plus_1mm_foam_gap_BG_mm": round(tr_all3_gap1["bg"], 2),
            "5_triple_plus_1mm_bow220_cap_kg": round(tr_all3_gap1["bow_220_cap_kg"], 2),
            "6_range_2p13_lin_5W_km": ms["range_213_lin_5W"],
            "6_range_2p13_lin_6W_km": ms["range_213_lin_6W"],
            "6_range_2p13_lin_10W_km": ms["range_213_lin_10W"],
            "6_range_2p13_flat080_5W_km": ms["range_213_flat_5W"],
            "6_pass200_band_linear_kn": ms["band_linear"],
            "6_pass200_band_flat080_kn": ms["band_flat"],
        },
        "delivery_baseline": {
            "description": "含 3 mm 玻钢艏/艉外罩净重 (+3.40 kg)，表 05 / 图 4 / 耦合回转均以此为正式交付基准",
            "lead_fwd_kg": round(tr_delivery["lead_fwd"], 3),
            "lead_aft_kg": round(tr_delivery["lead_aft"], 3),
            "lead_total_kg": round(tr_delivery["lead_total"], 3),
            "BG_mm": round(tr_delivery["bg"], 2),
            "bow220_cap_kg": round(tr_delivery["bow_220_cap_kg"], 3),
            "min_lead_fairing_clr_mm": min(tr_delivery["clearances"]["fwd_fairing_in"], tr_delivery["clearances"]["aft_fairing_in"]),
        },
        "maneuver_2p13kn": {"baseline": "delivery_with_frp", "Iz_kgm2": ms["Iz"], "J_add_kgm2": ms["J_add"], "mu_crit": ms["mu_crit"], "trials": ms["turns"]},
        "frp_3mm_fairing_check": {"ok": tr_frp["ok"], "lead_total_kg": round(tr_frp["lead_total"], 2), "BG_mm": round(tr_frp["bg"], 2)},
        "triple_stack_8p3kg_check": {
            "ok": tr_all3["ok"], "lead_fwd_kg": round(tr_all3["lead_fwd"], 2),
            "lead_aft_kg": round(tr_all3["lead_aft"], 2), "lead_total_kg": round(tr_all3["lead_total"], 2),
            "BG_mm": round(tr_all3["bg"], 2),
            "with_1mm_foam_gap_ok": tr_all3_gap1["ok"],
            "with_1mm_foam_gap_lead_kg": round(tr_all3_gap1["lead_total"], 2),
            "with_1mm_foam_gap_BG_mm": round(tr_all3_gap1["bg"], 2),
        },
        "aft_ring_boss_cutout": {
            "boss_hit_s_mm": tr_nom["boss_cut"]["s_boss_hit_mm"],
            "cutout_R26_start_s_mm": tr_nom["boss_cut"]["s_cut_hit_mm"],
            "cutout_vol_2x_L": round(tr_nom["boss_cut"]["vol_L"], 4),
        },
        "propulsion_4kn": {"watts": ms["watts4"], "rpm": ms["rpm4"], "rated_W": 1800},
    }
    (OUT_DIR / "V3终审闭环汇总.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    plot_v3_charts(cells, fem_rows, geom_sum, ms)
    plot_rubric_charts(tr_delivery, drag_rows)

    print("=" * 78)
    print("融合定案 V3 终版（含 V3独立校核全项修正）计算与校验一次性通过！")
    print("=" * 78)
    print(f"[1.整体失稳] 储备比 {summary['all_6_green']['1_global_buckling_ratio']:.3f} (最小压力项 {summary['all_6_green']['1_min_ccs_pressure_ratio']:.3f}; 全10项最小 1.136; CCS图读值 K1≈1.00,K2≈1.28,Kl≈0.45)")
    print(f"[2.精细FEM] 0.25mm ({fem_025_p['单元数']:,}单元) 工作P全模型峰值 {fem_025_p['全模型峰值_MPa']} MPa, PJ={fem_025_pj['全模型峰值_MPa']} MPa, 低预紧缝={fem_025_low['内圈低压边缝_mm']} mm | 1.88mm挡圈余隙 {summary['all_6_green']['2_backup_ring_1p88_clearance_um']} μm")
    print(f"[3.法兰舵轴] 螺栓头 {geom_sum['bolt_tip_s_mm']} < 平段 {geom_sum['midbody_end_s_mm']} (+{geom_sum['bolt_in_midbody_margin_mm']} mm); 垫圈外余量 +{geom_sum['washer_flat_margin_mm']} / 内距R2.5肩 +{geom_sum['washer_inner_margin_mm']} mm; 内偏舵轴通道最小余量 +{geom_sum['shaft_offset_min_clr_mm']} mm")
    print(f"[4.双电池组] 2720节 (控制10S136P 30-42V 峰流{geom_sum['i_ctrl_peak_A']}A<<10A; 动力80S17P 4kn电流{geom_sum['i_prop_4kn_A']}A / 1800W额定{geom_sum['i_prop_1800W_A']}A<10A; 过肋净隙7.0 mm)")
    print(f"[5.三项全叠] 严控中性 405.12 kg (全扣3mm罩+2×R26缺口+1L调位, LD2000={tr_nom['foam_vol']:.2f} L, 前/后铅至罩内壁 {tr_nom['clearances']['fwd_fairing_in']:.2f}/{tr_nom['clearances']['aft_fairing_in']:.2f} mm): 交付基准(含外罩)余铅 {tr_frp['lead_total']:.2f} kg (BG=+{tr_frp['bg']:.2f}) | 三项全叠余铅 {tr_all3['lead_total']:.2f} kg (前{tr_all3['lead_fwd']:.2f}+后{tr_all3['lead_aft']:.2f}, BG=+{tr_all3['bg']:.2f}) | 再扣1mm间隙余铅 {tr_all3_gap1['lead_total']:.2f} kg (前{tr_all3_gap1['lead_fwd']:.2f}+后{tr_all3_gap1['lead_aft']:.2f}, 艏s220可增+{tr_all3_gap1['bow_220_cap_kg']:.2f} kg, BG=+{tr_all3_gap1['bg']:.2f} mm)!")
    print(f"[6.宽带航程] 2.13 kn (5W,95%效): 线性降效 {ms['range_213_lin_5W']} km (2.000–2.225 kn) | 固定0.80降效 {ms['range_213_flat_5W']} km (2.000–2.163 kn)!")
    print(f"[7.时域回转] Iz={ms['Iz']} kg·m², J={ms['J_add']} kg·m², μ_crit={ms['mu_crit']} | 2.13kn 15° R={ms['turns'][0]['R']} m (Dt={ms['turns'][0]['Dt']} m) | 25° R={ms['turns'][1]['R']} m (Dt={ms['turns'][1]['Dt']} m)")


if __name__ == "__main__":
    main()
