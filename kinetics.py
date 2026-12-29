"""
kinetics.py — 反應動力學：反應模擬與反應級數判定程式（核心模組）

反應 A → 產物，速率式 r = -d[A]/dt = k[A]^n
"""
import numpy as np


# --------------------------------------------------------------------
# 1. 線性擬合（作者自行完成於課堂練習 Exam3practice，原封不動沿用）
#    最小平方法：y = a + b x
#    Sxx = Σ(x − x̄)²、Syy = Σ(y − ȳ)²、Sxy = Σ(x − x̄)(y − ȳ)
#    b = Sxy / Sxx、a = ȳ − b x̄、R² = Sxy² / (Sxx·Syy)
# --------------------------------------------------------------------
def linear_fit(x, y):
    x = np.array(x); y = np.array(y)
    Sxx = np.sum((x - np.mean(x))**2)
    Syy = np.sum((y - np.mean(y))**2)
    Sxy = np.sum((x - np.mean(x)) * (y - np.mean(y)))
    slope = Sxy / Sxx
    intercept = np.mean(y) - slope * np.mean(x)
    R_squared = Sxy**2 / (Sxx * Syy)
    return intercept, slope, R_squared


# --------------------------------------------------------------------
# 2. 解析解（積分速率式）
#    n = 0：[A] = [A]0 − k t        （[A] 不會小於 0）
#    n = 1：[A] = [A]0 · e^(−k t)
#    n = 2：1/[A] = 1/[A]0 + k t
# --------------------------------------------------------------------
def analytic(n, k, A0, t):
    t = np.array(t, dtype=float)
    if n == 0:
        return np.maximum(A0 - k * t, 0.0)
    elif n == 1:
        return A0 * np.exp(-k * t)
    elif n == 2:
        return 1.0 / (1.0 / A0 + k * t)
    else:
        raise ValueError('解析解只支援 n = 0, 1, 2')


# --------------------------------------------------------------------
# 3. Euler 法數值模擬
#    d[A]/dt = −k[A]^n
#    [A]_(i+1) = [A]_i − k [A]_i^n · Δt
#    任意 n（包含分數級數）都能算，這是它比解析解好用的地方
# --------------------------------------------------------------------
def simulate_euler(n, k, A0, t_end, dt):
    steps = int(round(t_end / dt))
    t = np.linspace(0, steps * dt, steps + 1)
    A = np.zeros(steps + 1)
    A[0] = A0
    for i in range(steps):
        rate = k * A[i]**n if A[i] > 0 else 0.0
        A[i + 1] = max(A[i] - rate * dt, 0.0)   # 濃度不能是負的
    return t, A


# --------------------------------------------------------------------
# 4. 反應級數判定（積分法）
#    0 級：[A]   對 t 是直線，斜率 = −k
#    1 級：ln[A] 對 t 是直線，斜率 = −k
#    2 級：1/[A] 對 t 是直線，斜率 = +k
#    三種都做線性擬合，R² 最高的就是答案
# --------------------------------------------------------------------
def determine_order(t, A, A0=None, gap=0.002, method='R2'):
    t = np.array(t, dtype=float)
    A = np.array(A, dtype=float)
    ok = A > 0                       # ln 和 1/[A] 不能有 0
    t, A = t[ok], A[ok]
    if A0 is None:
        A0 = A[0]

    transforms = {0: A, 1: np.log(A), 2: 1.0 / A}
    sign = {0: -1, 1: -1, 2: 1}      # 斜率和 k 的正負關係
    results = {}
    for n, y in transforms.items():
        a, b, R2 = linear_fit(t, y)
        k = sign[n] * b
        results[n] = {'a': a, 'b': b, 'R2': R2, 'k': k,
                      'half_life': half_life(n, k, A0)}

        # 把擬合直線換回濃度 [A]，算「濃度空間」的殘差平方和 RSS
        y_fit = a + b * t
        if n == 0:
            A_fit = y_fit
        elif n == 1:
            A_fit = np.exp(y_fit)
        else:
            A_fit = 1.0 / np.where(y_fit > 0, y_fit, np.nan)
        results[n]['RSS'] = np.nansum((A - A_fit)**2)

    if method == 'R2':
        # 方法一（課本做法）：比較三張線性圖的 R²，越接近 1 越好
        ranked = sorted(results, key=lambda n: results[n]['R2'], reverse=True)
        best, second = ranked[0], ranked[1]
        ambiguous = (results[best]['R2'] - results[second]['R2']) < gap
    else:
        # 方法二（改良）：換回濃度後比較 RSS，越小越好
        # 原因：ln[A]、1/[A] 會把低濃度時的雜訊放大，R² 對 2 級反應不公平
        ranked = sorted(results, key=lambda n: results[n]['RSS'])
        best, second = ranked[0], ranked[1]
        ambiguous = results[second]['RSS'] < results[best]['RSS'] * (1 + 10 * gap)
    return best, results, ambiguous


def half_life(n, k, A0):
    """半衰期：0 級 [A]0/(2k)、1 級 ln2/k、2 級 1/(k[A]0)"""
    if k <= 0:
        return np.nan
    if n == 0:
        return A0 / (2 * k)
    if n == 1:
        return np.log(2) / k
    if n == 2:
        return 1.0 / (k * A0)


# --------------------------------------------------------------------
# 5. 雜訊分析（蒙地卡羅法）
#    量測值 = 真實值 + 雜訊，雜訊 ~ 常態分布 N(0, σ)，σ = level × [A]0
#    同一個雜訊大小重複做很多次，統計「判對級數的比例」和 k 的分布
# --------------------------------------------------------------------
def add_noise(A, level, A0, rng):
    return A + rng.normal(0.0, level * A0, size=len(A))


def t_for_conversion(n, k, A0, X=0.75):
    """反應到轉化率 X（預設 75%）所需時間，讓三種級數的實驗都做到差不多的程度
    0 級：t = X[A]0/k；1 級：t = −ln(1−X)/k；2 級：t = X/((1−X) k [A]0)"""
    if n == 0:
        return X * A0 / k
    if n == 1:
        return -np.log(1 - X) / k
    if n == 2:
        return X / ((1 - X) * k * A0)


def monte_carlo_order(n_true, k, A0, levels, trials=500, points=16, seed=0, method='R2'):
    rng = np.random.default_rng(seed)
    t = np.linspace(0, t_for_conversion(n_true, k, A0), points)
    A_true = analytic(n_true, k, A0, t)
    summary = {}
    for level in levels:
        correct = 0; unsure = 0; k_list = []
        for _ in range(trials):
            A_meas = add_noise(A_true, level, A0, rng)
            best, res, ambiguous = determine_order(t, A_meas, A0, method=method)
            if best == n_true:
                correct += 1
                k_list.append(res[best]['k'])
            if ambiguous:
                unsure += 1
        k_arr = np.array(k_list)
        summary[level] = {
            'accuracy': correct / trials,
            'unsure': unsure / trials,
            'k_mean': np.mean(k_arr) if len(k_arr) else np.nan,
            'k_std': np.std(k_arr) if len(k_arr) else np.nan,
            'k_all': k_arr,
        }
    return t, A_true, summary


# ====================================================================
# 6. 多反應物：A + B → C，速率 r = k[A]^a [B]^b
# ====================================================================
def simulate_AB(a, b, k, A0, B0, t_end, dt):
    """Euler 法同時算 [A]、[B]、[C]
    d[A]/dt = d[B]/dt = −r，d[C]/dt = +r，r = k[A]^a[B]^b"""
    steps = int(round(t_end / dt))
    t = np.linspace(0, steps * dt, steps + 1)
    A = np.zeros(steps + 1); B = np.zeros(steps + 1); C = np.zeros(steps + 1)
    A[0], B[0] = A0, B0
    for i in range(steps):
        r = k * max(A[i], 0)**a * max(B[i], 0)**b
        A[i + 1] = max(A[i] - r * dt, 0.0)
        B[i + 1] = max(B[i] - r * dt, 0.0)
        C[i + 1] = C[i] + r * dt
    return t, A, B, C


def initial_rate(a, b, k, A0, B0, conversion=0.10, points=6, noise=0.0, rng=None):
    """模擬一次實驗：只量反應剛開始、轉化率約 10% 以內的一小段，
    用直線斜率估初速率 r0（實驗上就是「只看前 10% 的反應」）
    有雜訊時，濃度量測值加上 σ = noise × [A]0 的常態雜訊"""
    r_guess = k * A0**a * B0**b
    t_short = conversion * min(A0, B0) / r_guess
    t, A, _, _ = simulate_AB(a, b, k, A0, B0, t_short, t_short / 200)
    idx = np.linspace(0, len(t) - 1, points).astype(int)
    t_m, A_m = t[idx], A[idx]
    if noise > 0:
        A_m = A_m + rng.normal(0, noise * A0, size=points)
    _, slope, _ = linear_fit(t_m, A_m)
    return -slope


def fit_initial_rates(A0_list, B0_list, r0_list):
    """初速率法：ln r0 = ln k + a·ln[A]0 + b·ln[B]0
    三個未知數 → 多元線性回歸，用 np.linalg.lstsq 解 M·p = y"""
    A0_list = np.array(A0_list); B0_list = np.array(B0_list); r0_list = np.array(r0_list)
    M = np.column_stack([np.ones(len(A0_list)), np.log(A0_list), np.log(B0_list)])
    ok = r0_list > 0                     # 雜訊太大時斜率可能變正，那組實驗作廢
    M, y = M[ok], np.log(r0_list[ok])
    p, *_ = np.linalg.lstsq(M, y, rcond=None)
    lnk, a, b = p
    return np.exp(lnk), a, b


def isolation_kobs(a, b, k, A0, B0, t_end, points=16):
    """隔離法：B 大量過量（B0 >> A0）時 [B] ≈ [B]0 幾乎不變
    r ≈ k_obs [A]^a，k_obs = k[B]0^b（假 a 級）
    回傳：判定出的 a、k_obs"""
    t, A, _, _ = simulate_AB(a, b, k, A0, B0, t_end, t_end / 2000)
    idx = np.linspace(0, len(t) - 1, points).astype(int)
    best, res, _ = determine_order(t[idx], A[idx], A0, method='RSS')
    return best, res[best]['k']


# ====================================================================
# 7. 連續反應：A → B → C（皆為 1 級，速率常數 k1、k2）
# ====================================================================
def simulate_series(k1, k2, A0, t_end, dt):
    """Euler 法：d[A]/dt = −k1[A]、d[B]/dt = k1[A] − k2[B]、d[C]/dt = k2[B]"""
    steps = int(round(t_end / dt))
    t = np.linspace(0, steps * dt, steps + 1)
    A = np.zeros(steps + 1); B = np.zeros(steps + 1); C = np.zeros(steps + 1)
    A[0] = A0
    for i in range(steps):
        A[i + 1] = A[i] - k1 * A[i] * dt
        B[i + 1] = B[i] + (k1 * A[i] - k2 * B[i]) * dt
        C[i + 1] = C[i] + k2 * B[i] * dt
    return t, A, B, C


def series_analytic(k1, k2, A0, t):
    """解析解（k1 ≠ k2）：
    [A] = [A]0 e^(−k1 t)
    [B] = [A]0 k1/(k2 − k1) · (e^(−k1 t) − e^(−k2 t))
    [C] = [A]0 − [A] − [B]"""
    t = np.array(t, dtype=float)
    A = A0 * np.exp(-k1 * t)
    B = A0 * k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))
    return A, B, A0 - A - B


def series_tmax(k1, k2, A0):
    """[B] 最大的時間：t_max = ln(k1/k2)/(k1 − k2)，代回解析解得 [B]max"""
    tmax = np.log(k1 / k2) / (k1 - k2)
    _, Bmax, _ = series_analytic(k1, k2, A0, tmax)
    return tmax, float(Bmax)


# ====================================================================
# 8. Arrhenius：k = A·e^(−Ea/RT) → ln k = ln A − (Ea/R)(1/T)
#    x = 1/T、y = ln k 做線性擬合（同樣用 linear_fit）
#    斜率 b = −Ea/R → Ea = −bR；截距 a = ln A → A = e^a
# ====================================================================
R_GAS = 8.314   # J/(mol·K)


def arrhenius_fit(T, k):
    a, b, R2 = linear_fit(1.0 / np.array(T), np.log(np.array(k)))
    Ea = -b * R_GAS          # J/mol
    A_pre = np.exp(a)
    return Ea, A_pre, R2
