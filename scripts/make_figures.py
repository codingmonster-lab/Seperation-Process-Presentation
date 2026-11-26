"""발표자료 그림·검증 계산.

1) McCabe–Thiele 계단 작도 코드 구현 → 교재 Example 21.2(벤젠–톨루엔)로 테스트
2) 같은 코드로 DWSIM UNIFAC 평형점(101.3 kPa, 224점)을 사용해 메탄올–물 작도 재현
3) 팀 DWSIM 결과(xlsx, 박태현 TAC 문서)로 단수–환류비, TAC, 단별 프로파일 그림 생성

실행:  python scripts/make_figures.py   (발표자료 폴더에서)
출력:  figures/*.png, data/verification.json
"""
import json
import os

import matplotlib
import numpy as np
from matplotlib import font_manager
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FIG = os.path.join(ROOT, "figures")
DATA = os.path.join(ROOT, "data")
os.makedirs(FIG, exist_ok=True)

# ---------- style (validated reference palette, light surface) ----------
for f in ["NanumGothic-Regular.ttf", "NanumGothic-Bold.ttf"]:
    p = os.path.expanduser(f"~/.fonts/{f}")
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)
SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
C1, C2, C3, C4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
plt.rcParams.update({
    "font.family": ["NanumGothic", "DejaVu Sans"], "axes.unicode_minus": False, "font.size": 12,
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.spines.top": False,
    "axes.spines.right": False, "lines.linewidth": 2, "legend.frameon": False,
    "axes.titlesize": 13, "axes.titleweight": "bold",
})


# ---------- McCabe–Thiele core ----------
class Equilibrium:
    """y_e(x) and its inverse x_e(y) on [0, 1]."""

    def __init__(self, y_of_x):
        self.y = y_of_x

    def x(self, y):
        if y <= 0:
            return 0.0
        if y >= 1:
            return 1.0
        return brentq(lambda x: self.y(x) - y, 0.0, 1.0, xtol=1e-14)


def alpha_eq(a):
    return Equilibrium(lambda x: a * x / (1 + (a - 1) * x))


def table_eq(xs, ys):
    f = PchipInterpolator(xs, ys)
    return Equilibrium(lambda x: float(f(min(max(x, 0.0), 1.0))))


def q_intersection(xF, xD, R, q):
    """Intersection of rectifying line and q-line."""
    m = R / (R + 1)
    b = xD / (R + 1)
    if abs(q - 1) < 1e-12:
        x = xF
    else:
        s = q / (q - 1)
        x = (b + xF / (q - 1)) / (s - m)
    return x, m * x + b


def r_min(eq, xF, xD, q):
    """Minimum reflux: feed pinch, checked against tangent pinch on the rectifying side."""
    if abs(q - 1) < 1e-12:
        xp = xF
    else:
        s = q / (q - 1)
        xp = brentq(lambda x: eq.y(x) - (s * x - xF / (q - 1)), 1e-9, 1 - 1e-9)
    xs = np.linspace(xp, xD - 1e-6, 4000)
    slope = max((xD - eq.y(x)) / (xD - x) for x in xs)  # L/V at minimum reflux
    return slope / (1 - slope), xp, eq.y(xp)


def step_stages(eq, xF, xD, xB, R, q):
    """Step from the top; optimum feed switch. Returns list of (x, y) stage corners."""
    xi, yi = q_intersection(xF, xD, R, q)
    m_r, b_r = R / (R + 1), xD / (R + 1)
    m_s = (yi - xB) / (xi - xB)

    def op(x, rect):
        return m_r * x + b_r if rect else xB + m_s * (x - xB)

    pts, y, rect, feed = [], xD, True, None
    for n in range(1, 400):
        x = eq.x(y)
        pts.append((x, y))
        if rect and x < xi:
            rect, feed = False, n
        if x <= xB:
            break
        y = op(x, rect)
    return dict(stages=len(pts), feed=feed, pts=pts, xi=xi, yi=yi, m_s=m_s)


def fenske_steps(eq, xD, xB):
    y, n = xD, 0
    while True:
        x = eq.x(y)
        n += 1
        if x <= xB:
            return n
        y = x


def draw(ax, eq, xF, xD, xB, R, q, res, title, lim=(0, 1)):
    xs = np.linspace(0, 1, 400)
    ax.plot(xs, [eq.y(x) for x in xs], color=C1, label="평형선")
    ax.plot([0, 1], [0, 1], color=INK2, lw=1, ls=":")
    xi, yi = res["xi"], res["yi"]
    ax.plot([xi, xD], [yi, xD], color=C3, label="정류부 조작선")
    ax.plot([xB, xi], [xB, yi], color=C2, label="탈거부 조작선")
    ax.plot([xF, xi], [xF, yi], color=INK2, lw=1.2, ls="--", label="q-line")
    sx, sy = [xD], [xD]
    for k, (x, y) in enumerate(res["pts"]):
        sx += [x, x]
        nxt = res["pts"][k + 1][1] if k + 1 < len(res["pts"]) else x
        sy += [y, nxt]
    ax.plot(sx, sy, color=INK, lw=1)
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_aspect("equal")
    ax.set_title(title)
    ax.set_xlabel("x (액상 몰분율)")
    ax.set_ylabel("y (기상 몰분율)")


out = {}

# ---------- 1) Test: Example 21.2 (McCabe) ----------
MWb, MWt = 78.0, 92.0


def molfrac(w):
    return (w / MWb) / (w / MWb + (1 - w) / MWt)


xF, xD, xB = molfrac(0.40), molfrac(0.97), molfrac(0.02)
F = 30000 / (100 / (40 / MWb + 60 / MWt))
D = F * (xF - xB) / (xD - xB)
eqA = alpha_eq(2.5)
cases = {"(i) 포화액체 q = 1": 1.0, "(ii) 20 °C 액체 q = 1.37": 1.37, "(iii) 2/3 증기 q = 1/3": 1 / 3}
ex = dict(xF=xF, xD=xD, xB=xB, F=F, D=D, B=F - D, Nmin_fenske=float(np.log(xD / (1 - xD) * (1 - xB) / xB) / np.log(2.5)),
          Nmin_steps=fenske_steps(eqA, xD, xB), cases={})
fig, axs = plt.subplots(1, 3, figsize=(15, 5.4))
for ax, (name, q) in zip(axs, cases.items()):
    res = step_stages(eqA, xF, xD, xB, 3.5, q)
    rm = r_min(eqA, xF, xD, q)[0]
    ex["cases"][name] = dict(q=q, Rmin=rm, stages=res["stages"], feed=res["feed"])
    draw(ax, eqA, xF, xD, xB, 3.5, q, res, f"{name}\n이상단 {res['stages']} (재비기 포함) · 공급단 {res['feed']}")
axs[0].legend(loc="lower right", fontsize=10)
fig.suptitle("구현 코드 테스트 · Example 21.2 벤젠–톨루엔 (α = 2.5, R = 3.5)", fontsize=14, fontweight="bold")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "ex212_mccabe.png"), dpi=160)
plt.close(fig)

# Raoult + Antoine (mmHg, °C) curve as the second test, cf. guide's Wagner-equation curve
ANT = {"B": (6.90565, 1211.033, 220.790), "T": (6.95464, 1344.800, 219.482)}


def psat(c, T):
    a, b, cc = ANT[c]
    return 10 ** (a - b / (T + cc))


def y_raoult(x):
    T = brentq(lambda T: x * psat("B", T) + (1 - x) * psat("T", T) - 760, 60, 130)
    return x * psat("B", T) / 760


eqR = table_eq(np.linspace(0, 1, 201), [y_raoult(x) for x in np.linspace(0, 1, 201)])
resR = step_stages(eqR, xF, xD, xB, 3.5, 1.0)
ex["raoult_antoine"] = dict(Rmin=r_min(eqR, xF, xD, 1.0)[0], stages=resR["stages"], feed=resR["feed"],
                            Nmin_steps=fenske_steps(eqR, xD, xB))

# Raoult + Wagner equation (the curve named in the project guide, p. 3)
# ln(P'/Pc) = (A t + B t^1.5 + C t^3 + D t^6) / (1 - t), t = 1 - T/Tc
# Tc (K), Pc (bar), A, B, C, D: Reid, Prausnitz & Poling, 4th ed., Appendix A
WAG = {"B": (562.2, 48.9, -6.98273, 1.33213, -2.62863, -3.33399),
       "T": (591.8, 41.0, -7.28607, 1.38091, -2.83433, -2.79168)}


def psat_w(c, T):
    Tc, Pc, A, B, C, D = WAG[c]
    t = 1 - T / Tc
    return Pc * np.exp((A * t + B * t ** 1.5 + C * t ** 3 + D * t ** 6) / (1 - t))


def y_wagner(x):
    T = brentq(lambda T: x * psat_w("B", T) + (1 - x) * psat_w("T", T) - 1.01325, 300, 420)
    return x * psat_w("B", T) / 1.01325


eqW = table_eq(np.linspace(0, 1, 201), [y_wagner(x) for x in np.linspace(0, 1, 201)])
resW = step_stages(eqW, xF, xD, xB, 3.5, 1.0)
rmW, xpW, ypW = r_min(eqW, xF, xD, 1.0)
ex["raoult_wagner"] = dict(Rmin=rmW, pinch=(xpW, ypW), stages=resW["stages"], feed=resW["feed"],
                           Nmin_steps=fenske_steps(eqW, xD, xB),
                           Tb_benzene_C=brentq(lambda T: psat_w("B", T) - 1.01325, 300, 420) - 273.15,
                           Tb_toluene_C=brentq(lambda T: psat_w("T", T) - 1.01325, 300, 420) - 273.15,
                           y_pinch_for_guide_Rmin_1p245=(xD + 1.245 * xF) / (1 + 1.245))
out["example_21_2"] = ex

# ---------- 2) Methanol–water with DWSIM UNIFAC points ----------
vle = np.loadtxt(os.path.join(DATA, "unifac_vle_101p3kPa.csv"), delimiter=",", skiprows=1)
eqM = table_eq(vle[:, 0], vle[:, 1])
mxF, mxD, mxB = 0.50, 0.9983, 0.0010
rmM, xp, yp = r_min(eqM, mxF, mxD, 1.0)
mw = dict(Rmin=rmM, pinch=(xp, yp), Nmin=fenske_steps(eqM, mxD, mxB))
for R in (0.9697, 0.99264):
    r = step_stages(eqM, mxF, mxD, mxB, R, 1.0)
    mw[f"R={R}"] = dict(stages=r["stages"], feed=r["feed"], trays=r["stages"] - 1)
out["methanol_water"] = mw
res = step_stages(eqM, mxF, mxD, mxB, 0.9697, 1.0)
fig, axs = plt.subplots(1, 2, figsize=(13, 6))
draw(axs[0], eqM, mxF, mxD, mxB, 0.9697, 1.0, res,
     f"전체 · 이상단 {res['stages']} (재비기 포함) · 공급 {res['feed']}번 트레이")
axs[0].plot([xp], [yp], "o", ms=8, color=C4, mec=SURF, mew=2, label="핀치 (0.500, 0.785)")
axs[0].legend(loc="lower right", fontsize=10)
draw(axs[1], eqM, mxF, mxD, mxB, 0.9697, 1.0, res, "탑정 확대 (x ≥ 0.90)", lim=(0.90, 1.0))
fig.suptitle("Python 재현 · 메탄올–물 101.3 kPa, DWSIM UNIFAC 평형점, R = 1.3 R_min = 0.9697",
             fontsize=14, fontweight="bold")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "mw_mccabe_python.png"), dpi=160)
plt.close(fig)

# ---------- 3) Reflux vs. number of DWSIM positions ----------
pos_cp = [26, 28, 30]
R_cp = [1.03967, 0.99264, 0.95775]
pos_dp = [26, 28, 30, 32, 34, 36]
R_dp = [1.08261, 1.03590, 1.00175, 0.97681, 0.95746, 0.94326]
fig, ax = plt.subplots(figsize=(8.5, 5))
ax.plot(pos_cp, R_cp, "-o", color=C1, ms=8, mec=SURF, mew=2, label="정압 101.3 kPa")
ax.plot(pos_dp, R_dp, "-o", color=C2, ms=8, mec=SURF, mew=2, label="체판 압력강하 반영")
ax.axhline(0.7459, color=INK2, lw=1, ls="--")
ax.text(36, 0.755, "R_min = 0.7459 (McCabe–Thiele)", ha="right", va="bottom", color=INK2, fontsize=10)
for x, y in zip(pos_cp, R_cp):
    ax.annotate(f"{y:.3f}", (x, y), textcoords="offset points", xytext=(0, -18), ha="center", fontsize=10, color=INK)
for x, y in zip(pos_dp, R_dp):
    ax.annotate(f"{y:.3f}", (x, y), textcoords="offset points", xytext=(0, 9), ha="center", fontsize=10, color=INK)
ax.set_xlabel("DWSIM 위치 수 (전응축기·부분재비기 포함)")
ax.set_ylabel("사양 충족 환류비 R_D")
ax.set_ylim(0.70, 1.13)
ax.set_xticks(pos_dp)
ax.legend(loc="upper right")
ax.set_title("x_D ≥ 0.9983, x_B ≤ 0.001을 동시에 만족하는 환류비")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "reflux_vs_stages.png"), dpi=160)
plt.close(fig)

# ---------- 4) TAC, 3-year basis (박태현) ----------
trays = [53, 57, 61, 66, 70, 74]
util = np.array([1942392, 1898141, 1865511, 1841252, 1822332, 1808041]) / 1e6
capa = np.array([1146064, 1152390, 1164257, 1187831, 1206291, 1228578]) / 1e6
tac = util + capa
fig, axs = plt.subplots(1, 2, figsize=(13, 5), gridspec_kw=dict(width_ratios=[1.25, 1]))
xpos = np.arange(len(trays))
axs[0].bar(xpos, util, width=0.62, color=C1, label="유틸리티비 (스팀·냉각수)")
axs[0].bar(xpos, capa - 0.012, bottom=util + 0.012, width=0.62, color=C2, label="연간화 설비비 (투자비 ÷ 3년)")
for i, t in enumerate(tac):
    axs[0].text(i, t + 0.05, f"{t:.3f}", ha="center", fontsize=11, color=INK)
axs[0].set_xticks(xpos, [f"{n}장\n({p} 위치)" for n, p in zip(trays, pos_dp)])
axs[0].set_ylabel("백만 USD/년")
axs[0].set_ylim(0, 4.1)
axs[0].set_title("TAC 구성 · 실제 체판 수 (DWSIM 이론단 위치 수)")
axs[0].legend(loc="upper center", ncol=2, fontsize=10.5, bbox_to_anchor=(0.5, 1.0))
axs[0].grid(axis="x", visible=False)
d = (tac - tac.min()) * 1e3
axs[1].axvspan(60, 71, color=C3, alpha=0.10, lw=0)
axs[1].text(65.5, 30, "61–70장\n거의 평탄", ha="center", va="center", fontsize=11, color=INK2)
axs[1].plot(trays, d, "-o", color=C1, ms=8, mec=SURF, mew=2)
offs = {53: (8, 2, "left"), 57: (8, 4, "left"), 61: (6, 9, "left"), 66: (0, 9, "center"), 70: (0, 9, "center"),
        74: (0, 9, "center")}
for n, v in zip(trays, d):
    dx, dy, ha = offs[n]
    axs[1].annotate(f"+{v:.1f}" if v > 0.05 else "최저", (n, v), textcoords="offset points", xytext=(dx, dy),
                    ha=ha, fontsize=11, color=INK)
axs[1].set_xlabel("실제 체판 수 (장)")
axs[1].set_ylabel("최저 TAC 대비 증가 (천 USD/년)")
axs[1].set_ylim(-5, 70)
axs[1].set_title("최저 TAC 대비 증가 · 74장에서 반등")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "tac_3yr.png"), dpi=160)
plt.close(fig)

# ---------- 5) Stage profile: 57 positions, eta_M = 0.4603, R = 1.09 (revised ΔP input) ----------
dump = json.load(open(os.path.join(DATA, "xlsx_dump.json")))
rows = []
for r in dump["28_1.09"]:
    v = r[0][1] if r else None
    if v and v.split() and v.split()[0].isdigit() and len(v.split()) >= 14:
        s = v.split()
        rows.append((int(s[0]), float(s[1]), float(s[2]), float(s[3]), float(s[8])))
rows.sort()
st = np.array([r[0] for r in rows])
P = np.array([r[1] for r in rows]) / 1e3
T = np.array([r[2] for r in rows]) - 273.15
# Input pressure (28_입력압력) vs. pressure DWSIM actually used: flag stages that differ by > 0.5 kPa
p_in = {}
for r in dump["28_입력압력"]:
    c = dict(r)
    a = next((v for k, v in c.items() if k.startswith("A")), None)
    pa = next((v for k, v in c.items() if k.startswith("C")), None)
    if a and a.isdigit() and pa:
        p_in[int(a)] = float(pa) / 1e3
bad = [i for i, s in enumerate(st) if s in p_in and abs(P[i] - p_in[s]) > 0.5]
ok = np.array([i not in bad for i in range(len(st))])
fig, axs = plt.subplots(1, 2, figsize=(11, 5.6), sharey=True)
axs[0].plot(T[ok], st[ok], color=C2)
axs[0].set_xlabel("온도 (°C)")
axs[0].set_ylabel("DWSIM 위치 (1 = 전응축기, 57 = 재비기)")
axs[0].set_title("단별 온도")
axs[1].plot(P[ok], st[ok], color=C1)
axs[1].set_xlabel("압력 (kPa, abs)")
axs[1].set_title("단별 압력 · 체판 ΔP 누적")
for i in bad:
    axs[0].plot([T[i]], [st[i]], "x", ms=9, mew=2.2, color=C4)
    axs[1].plot([P[i]], [st[i]], "x", ms=9, mew=2.2, color=C4)
    axs[1].annotate(f"Stage {st[i]}: 입력 {p_in[st[i]]:.1f} kPa인데\nDWSIM에는 {P[i]:.1f} kPa로 들어감",
                    (P[i], st[i]), textcoords="offset points", xytext=(14, -6), fontsize=9.5, color=INK,
                    va="center")
for ax in axs:
    ax.axhline(46, color=INK2, lw=1, ls="--")
axs[0].text(T.min() + 0.5, 45, "공급 위치 46", va="bottom", color=INK2, fontsize=10)
axs[0].invert_yaxis()
axs[1].annotate(f"탑정 {P[0]:.1f} kPa", (P[0], 1), textcoords="offset points", xytext=(8, 8), fontsize=10)
axs[1].annotate(f"탑저 {P[-1]:.1f} kPa", (P[-1], 57), textcoords="offset points", xytext=(-90, -4), fontsize=10)
axs[0].annotate(f"{T[0]:.1f} °C", (T[0], 1), textcoords="offset points", xytext=(8, 8), fontsize=10)
axs[0].annotate(f"{T[-1]:.1f} °C", (T[-1], 57), textcoords="offset points", xytext=(-60, -4), fontsize=10)
fig.suptitle("실제 트레이 55장 + 재비기 · η_M = 0.4603 · R = 1.09 (DWSIM, 설계 탑경 기준 ΔP 반영)",
             fontsize=13, fontweight="bold")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "profile_57.png"), dpi=160)
plt.close(fig)
out["profile_57"] = dict(R=1.09, T_top=T[0], T_bot=T[-1], P_top=P[0], P_bot=P[-1], dP=P[-1] - P[0],
                         pressure_input_mismatch=[dict(stage=int(st[i]), P_input_kPa=p_in[st[i]],
                                                       P_dwsim_kPa=P[i], T_C=T[i]) for i in bad])

# ---------- 6) Methanol end uses (IRENA & Methanol Institute 2021, Fig. 6, 2019 data) ----------
uses = [  # (label, share %, group)
    ("포름알데히드", 25, "chem"), ("MTO (메탄올→올레핀)", 25, "chem"), ("가솔린 혼합·연소", 14, "fuel"),
    ("MTBE", 11, "fuel"), ("아세트산", 8, "chem"), ("기타", 5, "other"), ("DME", 3, "fuel"),
    ("바이오디젤", 3, "fuel"), ("MMA", 2, "chem"), ("메틸아민", 2, "chem"), ("클로로메탄", 2, "chem"),
]
gcol = {"chem": C1, "fuel": C2, "other": "#9a9893"}
fig, ax = plt.subplots(figsize=(8.5, 6.2))
ypos = np.arange(len(uses))[::-1]
ax.barh(ypos, [u[1] for u in uses], height=0.62, color=[gcol[u[2]] for u in uses])
for y, (lab, v, g) in zip(ypos, uses):
    ax.text(v + 0.5, y, f"{v} %", va="center", fontsize=11, color=INK)
ax.set_yticks(ypos, [u[0] for u in uses])
ax.set_xlim(0, 30)
ax.set_xlabel("세계 메탄올 소비 비율 (%)")
ax.grid(axis="y", visible=False)
ax.tick_params(axis="y", length=0)
from matplotlib.patches import Patch  # noqa: E402
ax.legend(handles=[Patch(color=C1, label="화학 원료 (약 2/3)"), Patch(color=C2, label="연료 (약 1/3)"),
                   Patch(color="#9a9893", label="기타")], loc="lower right")
ax.set_title("메탄올 용도별 소비 비율 (2019, 약 98 Mt)")
fig.text(0.01, 0.01, "자료: IRENA & Methanol Institute (2021), Innovation Outlook: Renewable Methanol, Fig. 6 (MMSA 2020 기반)",
         fontsize=8.5, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(FIG, "methanol_end_uses.png"), dpi=160)
plt.close(fig)

# ---------- 7) Process schematic for the design-basis slide ----------
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

fig, ax = plt.subplots(figsize=(7.2, 2.6))
ax.set_xlim(0, 11.5)
ax.set_ylim(0, 4)
ax.set_aspect("equal")
ax.axis("off")


def arrow(p0, p1, color=INK2):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=15, lw=1.8, color=color,
                                 shrinkA=0, shrinkB=0))


def box(x, y, w, h, fc, ec):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc=fc, ec=ec, lw=1.8))


box(0.05, 1.25, 2.2, 1.5, "#eef3fa", C1)
ax.text(1.15, 2.33, "합성 반응기", ha="center", va="center", fontsize=12.5, fontweight="bold", color=INK)
ax.text(1.15, 1.7, "CO₂ + 3H₂ →\nCH₃OH + H₂O", ha="center", va="center", fontsize=9.5, color=INK2, linespacing=1.3)
arrow((2.25, 2.0), (4.6, 2.0))
ax.text(3.42, 2.2, "조메탄올 20 t/h", ha="center", va="bottom", fontsize=11.5, color=INK)
ax.text(3.42, 1.8, "$x_F$ = 0.50, 포화액체", ha="center", va="top", fontsize=10.5, color=INK2)
box(4.6, 0.45, 0.95, 3.1, SURF, C1)
for yy in np.linspace(0.75, 3.25, 9):
    ax.plot([4.68, 5.47], [yy, yy], color=GRID, lw=1.4)
ax.text(5.075, 2.0, "체판탑", ha="center", va="center", fontsize=11, fontweight="bold", color=INK,
        bbox=dict(fc=SURF, ec="none", pad=1.5))
# condenser and reboiler
ax.add_patch(plt.Circle((6.45, 3.55), 0.3, fc="#eef3fa", ec=C1, lw=1.8))
ax.text(6.45, 3.55, "C", ha="center", va="center", fontsize=11, fontweight="bold", color=C1)
ax.plot([5.075, 5.075, 6.15], [3.55, 3.8, 3.8], color=INK2, lw=1.8)
ax.add_patch(plt.Circle((6.45, 0.45), 0.3, fc="#fdf0ea", ec=C2, lw=1.8))
ax.text(6.45, 0.45, "R", ha="center", va="center", fontsize=11, fontweight="bold", color=C2)
ax.plot([5.075, 5.075, 6.15], [0.45, 0.2, 0.2], color=INK2, lw=1.8)
ax.text(6.45, 3.02, "전응축기", ha="center", va="top", fontsize=10, color=INK2)
ax.text(6.45, 0.98, "부분재비기", ha="center", va="bottom", fontsize=10, color=INK2)
arrow((6.75, 3.55), (7.6, 3.55), C1)
arrow((6.75, 0.45), (7.6, 0.45), C2)
ax.text(7.7, 3.72, "탑정 D · 메탄올", ha="left", va="center", fontsize=11.5, fontweight="bold", color=C1)
ax.text(7.7, 3.25, "$x_D$ ≥ 0.9983 (물 ≤ 0.1 wt%)", ha="left", va="center", fontsize=10.5, color=INK)
ax.text(7.7, 0.68, "탑저 B · 물", ha="left", va="center", fontsize=11.5, fontweight="bold", color=C2)
ax.text(7.7, 0.22, "$x_B$ ≤ 0.001", ha="left", va="center", fontsize=10.5, color=INK)
fig.tight_layout(pad=0.15)
fig.savefig(os.path.join(FIG, "process_schematic.png"), dpi=170)
plt.close(fig)

json.dump(out, open(os.path.join(DATA, "verification.json"), "w"), ensure_ascii=False, indent=1, default=float)
print(json.dumps(out, ensure_ascii=False, indent=1, default=float))
