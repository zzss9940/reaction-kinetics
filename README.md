# 反應動力學：反應模擬與反應級數判定程式（Reaction Kinetics）

計算機程式（CHEME1004-02）Term Project　｜　作者：謝銘洲

---

## 1. 程式功能與目的

化工動力學最常見的問題是：拿到一組「時間－濃度」實驗數據，要判斷反應是幾級、速率常數 k 是多少。課本的做法是把數據分別換成 [A]、ln[A]、1/[A] 對時間作圖，看哪一張最直。手算這件事很慢，而且**真實數據一定有雜訊**，換成 ln 和倒數之後雜訊會被放大，常常判錯。

本程式要解決的問題：

1. **反應模擬**：給定級數、k、初濃度，用數值方法（Euler 法）算出濃度隨時間的變化，並和解析解比較誤差。
2. **級數判定**：給一組時間－濃度數據，自動判斷 0／1／2 級並求出 k 與半衰期。
3. **雜訊分析**：用蒙地卡羅法量化「雜訊多大時，級數還判得準」，並提出比 R² 更可靠的判定方法（RSS 法）。
4. **多反應物**：反應 A + B → C、r = k[A]ᵃ[B]ᵇ，用初速率法（多元線性回歸）與隔離法求 a、b、k。
5. **連續反應** A → B → C：找出中間產物 B 濃度最高的時間（在工業上就是「何時停止反應可以拿到最多 B」）。
6. **Arrhenius 分析**：由不同溫度下的 k 求活化能 Ea，並分析 k 的量測誤差對 Ea 的影響。

---

## 2. 主要原理與理論依據

### 變數定義

| 符號 | 意義 | 單位 |
|---|---|---|
| [A]、[B]、[C] | 物質濃度 | M（mol/L） |
| [A]₀、[B]₀ | 初濃度 | M |
| t | 時間 | s |
| n、a、b | 反應級數（對 A、對 B） | 無 |
| k | 速率常數 | 依級數而定 |
| r | 反應速率 | M/s |
| Δt | Euler 法的時間步長 | s |
| T | 絕對溫度 | K |
| Ea | 活化能 | J/mol |
| R | 氣體常數 8.314 | J/(mol·K) |
| σ | 雜訊（常態分布）的標準差 | M |

### 2.1 速率式與積分速率式

反應 A → 產物，速率式：

$$ r = -\frac{d[A]}{dt} = k[A]^n $$

積分後得到三種級數的解析解，以及「換成直線」的方式：

| 級數 | 積分速率式 | 畫成直線 | 斜率 | 半衰期 t½ |
|---|---|---|---|---|
| 0 | [A] = [A]₀ − kt | [A] 對 t | −k | [A]₀ / 2k |
| 1 | ln[A] = ln[A]₀ − kt | ln[A] 對 t | −k | ln2 / k |
| 2 | 1/[A] = 1/[A]₀ + kt | 1/[A] 對 t | +k | 1 / (k[A]₀) |

### 2.2 Euler 法（數值解）

把微分方程式 d[A]/dt = −k[A]ⁿ 換成差分，每一步往前走 Δt：

$$ [A]_{i+1} = [A]_i - k[A]_i^{\,n}\,\Delta t $$

優點是任意 n（包括分數級數）與多條方程式（多反應物、連續反應）都能算。誤差約與 Δt 成正比，本程式用解析解驗證。

### 2.3 最小平方法線性擬合

直線 y = a + bx：

$$ S_{xx}=\sum (x_i-\bar{x})^2,\quad S_{yy}=\sum (y_i-\bar{y})^2,\quad S_{xy}=\sum (x_i-\bar{x})(y_i-\bar{y}) $$

$$ b=\frac{S_{xy}}{S_{xx}},\qquad a=\bar{y}-b\bar{x},\qquad R^2=\frac{S_{xy}^2}{S_{xx}S_{yy}} $$

### 2.4 級數判定的兩種方法

- **方法一：R² 法（課本做法）**　分別對 [A]、ln[A]、1/[A] 做線性擬合，R² 最接近 1 的就是答案。
- **方法二：RSS 法（本專題的改良）**　把三條擬合直線都換回濃度：

$$ [A]_{fit}^{(0)} = a+bt,\qquad [A]_{fit}^{(1)} = e^{a+bt},\qquad [A]_{fit}^{(2)} = \frac{1}{a+bt} $$

　再比較濃度空間的殘差平方和，最小的就是答案：

$$ RSS = \sum_i \left([A]_i - [A]_{fit,i}\right)^2 $$

　**為什麼要改良**：量測雜訊是加在 [A] 上的。取 ln 或倒數時，[A] 越小，同樣的雜訊被放得越大（例如 d(1/[A]) = −d[A]/[A]²），使 1、2 級的線性圖看起來「不夠直」，R² 法就會偏向判成 0 級。RSS 法在同一個尺度（濃度）上比較三種模型，比較公平。

　若前兩名的差距太小（R² 差 < 0.002，或 RSS 差 < 2%），程式會回報「數據不足以判定」。

### 2.5 雜訊模型與蒙地卡羅法

量測值 = 真實值 + 雜訊：

$$ [A]_{meas} = [A]_{true} + \varepsilon,\qquad \varepsilon \sim N(0,\ \sigma^2),\quad \sigma = \text{level}\times[A]_0 $$

同一個雜訊大小重複 500 次，統計判對率與 k 的平均值 ± 標準差。為了公平比較，三種級數都取到轉化率 75% 的時間：

$$ t_{0}=\frac{0.75[A]_0}{k},\qquad t_{1}=\frac{-\ln(0.25)}{k},\qquad t_{2}=\frac{3}{k[A]_0} $$

### 2.6 多反應物：初速率法與隔離法

速率式 r = k[A]ᵃ[B]ᵇ。

**初速率法**：反應剛開始時 [A] ≈ [A]₀、[B] ≈ [B]₀，取對數後是一個三變數的線性關係：

$$ \ln r_0 = \ln k + a\ln[A]_0 + b\ln[B]_0 $$

做 9 組實驗（[A]₀、[B]₀ 各取 0.5、1、2 M），寫成矩陣 M·p = y，用 `np.linalg.lstsq` 以最小平方法一次解出 p = (ln k, a, b)。每組實驗只量到轉化率 10%，用前段數據的斜率估 r₀。

**隔離法**：讓 B 大量過量（[B]₀ ≥ 50[A]₀），[B] 幾乎不變，速率變成假 a 級：

$$ r \approx k_{obs}[A]^a,\qquad k_{obs}=k[B]_0^{\,b}\ \Rightarrow\ \ln k_{obs}=\ln k + b\ln[B]_0 $$

先用 2.4 的方法判定 a、求 k_obs；再換不同 [B]₀，ln k_obs 對 ln[B]₀ 的斜率就是 b。

### 2.7 連續反應 A → B → C

$$ \frac{d[A]}{dt}=-k_1[A],\qquad \frac{d[B]}{dt}=k_1[A]-k_2[B],\qquad \frac{d[C]}{dt}=k_2[B] $$

解析解（k₁ ≠ k₂）：

$$ [B]=\frac{k_1[A]_0}{k_2-k_1}\left(e^{-k_1t}-e^{-k_2t}\right),\qquad t_{max}=\frac{\ln(k_1/k_2)}{k_1-k_2} $$

### 2.8 Arrhenius 方程式

$$ k = A\,e^{-E_a/RT}\ \Rightarrow\ \ln k=\ln A-\frac{E_a}{R}\cdot\frac{1}{T} $$

令 x = 1/T、y = ln k 做線性擬合：斜率 b = −Ea/R，所以 Ea = −bR；截距 a = ln A。

---

## 3. 安裝與使用方式

**執行環境**：Python 3.9 以上（作者使用 VS Code）

**必要套件**：numpy、matplotlib

```bash
git clone https://github.com/zzss9940/reaction-kinetics.git
cd reaction-kinetics
pip install -r requirements.txt
python main.py
```

執行後出現選單，輸入編號即可：

```
===== 反應動力學：反應模擬與反應級數判定程式 =====
  1. 單一反應物：Euler 模擬 + 反應級數判定
  2. 雜訊分析：R² 法 vs RSS 法（蒙地卡羅）
  3. 多反應物 A + B → C：初速率法、隔離法
  4. 連續反應 A → B → C、Arrhenius 求活化能
  a. 全部執行
  q. 離開
```

每個部分也可以單獨執行，例如 `python demo_part2.py`。每個部分會在終端機印出計算結果，並存一張圖（`part1_result.png` 等）。

**不想安裝的話：用 Google Colab 直接在瀏覽器執行**

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/zzss9940/reaction-kinetics/blob/main/run_in_colab.ipynb)

點上面的按鈕，依序按每格的 ▶ 即可。

**用自己的實驗數據判定級數**：

```python
from kinetics import determine_order
t = [0, 5, 10, 15, 20, 25, 30]                 # 時間 (s)
A = [1.00, 0.67, 0.50, 0.40, 0.33, 0.29, 0.25] # 濃度 (M)
best, res, unsure = determine_order(t, A, method='RSS')
print(best, res[best]['k'], res[best]['half_life'], unsure)
```

---

## 4. 執行成果展示

### 4.1 單一反應物（`demo_part1.py`）

![part1](part1_result.png)

- 1 級反應（k = 0.1、Δt = 0.5 s）：Euler 法與解析解最大誤差 9.4 × 10⁻³ M。
- 真實 2 級、k = 0.1 的數據：三種假設的 R² 為 0.864（0 級）、0.966（1 級）、1.000（2 級），正確判定為 2 級，k = 0.1000，t½ = 10.00 s。

### 4.2 雜訊分析（`demo_part2.py`）

![part2](part2_noise.png)

每種雜訊大小重複 500 次的判對率：

| 真實級數 | 5% 雜訊・R² 法 | 5% 雜訊・RSS 法 | 10% 雜訊・R² 法 | 10% 雜訊・RSS 法 |
|---|---|---|---|---|
| 0 級 | 95.6% | 94.0% | 88.8% | 82.0% |
| 1 級 | 68.6% | 89.8% | 22.6% | 62.0% |
| 2 級 | 20.4% | 76.2% | 2.0% | 42.6% |

- 只要 5% 雜訊，R² 法對 2 級反應只剩 20% 判對（大多誤判成 0 級）；RSS 法提高到 76%。
- RSS 法的代價是 0 級在大雜訊時略降（10% 雜訊：88.8% → 82.0%）。
- 中間的圖是同一組 5% 雜訊的 2 級數據：R² 法判成 1 級，RSS 法判對。
- 1 級反應在 5% 雜訊下，k = 0.1020 ± 0.0073（真實 0.1）。

### 4.3 多反應物（`demo_part3.py`）

![part3](part3_multi.png)

真實值 a = 1、b = 2、k = 0.05：

| 方法 | a | b | k |
|---|---|---|---|
| 初速率法（無雜訊） | 0.987 | 2.013 | 0.0447 |
| 初速率法（1% 雜訊，300 次） | 0.957 ± 0.165 | 2.055 ± 0.175 | — |
| 隔離法 | 1（判定為 1 級） | 2.012 | 0.0492 |

- 初速率法用前 10% 轉化率的斜率估 r₀，會略低估 k（0.0447）。
- 隔離法 4 組實驗都正確判定對 A 為 1 級，b = 2.012，R² = 1.00000。

### 4.4 連續反應與 Arrhenius（`demo_part4.py`）

![part4](part4_series_arrhenius.png)

- k₁ = 0.3、k₂ = 0.1：解析解 t_max = 5.493 s、[B]max = 0.5774 M；Euler 法 t_max = 5.490 s、[B]max = 0.5778 M。
- k₂/k₁ 越大，B 越快被消耗：k₂/k₁ = 0.2 時 [B]max = 0.669 M，k₂/k₁ = 5 時只剩 0.134 M。
- Arrhenius（真實 Ea = 50 kJ/mol，11 個溫度 300–400 K）：k 有 5% 誤差時 Ea = 49.97 ± 0.45 kJ/mol，20% 誤差時 50.10 ± 1.96 kJ/mol。

---

## 5. 程式架構說明

```
reaction-kinetics/
├── kinetics.py        核心模組：所有計算函式
├── demo_part1.py      第 1 部分：模擬 + 級數判定
├── demo_part2.py      第 2 部分：雜訊分析
├── demo_part3.py      第 3 部分：多反應物
├── demo_part4.py      第 4 部分：連續反應 + Arrhenius
├── main.py            選單主程式
├── run_in_colab.ipynb Google Colab 版（瀏覽器直接執行）
└── requirements.txt
```

`kinetics.py` 的函式與對應原理：

| 函式 | 功能 | 對應原理 |
|---|---|---|
| `linear_fit(x, y)` | 最小平方法求 a、b、R² | 2.3 |
| `analytic(n, k, A0, t)` | 0／1／2 級解析解 | 2.1 |
| `simulate_euler(n, k, A0, t_end, dt)` | Euler 法模擬單一反應物 | 2.2 |
| `determine_order(t, A, method)` | 三種線性擬合，用 R² 或 RSS 判定級數、算 k | 2.1、2.4 |
| `half_life(n, k, A0)` | 半衰期 | 2.1 |
| `add_noise`、`t_for_conversion` | 加入常態雜訊、計算轉化率 75% 的時間 | 2.5 |
| `monte_carlo_order(...)` | 重複多次統計判對率與 k 的分布 | 2.5 |
| `simulate_AB(a, b, k, A0, B0, ...)` | Euler 法模擬 A + B → C | 2.2、2.6 |
| `initial_rate(...)` | 用前 10% 轉化率估初速率 r₀ | 2.6 |
| `fit_initial_rates(A0s, B0s, r0s)` | 多元線性回歸（`np.linalg.lstsq`）求 a、b、k | 2.6 |
| `isolation_kobs(...)` | 隔離法求假一級的 k_obs | 2.6 |
| `simulate_series`、`series_analytic`、`series_tmax` | 連續反應的數值解、解析解、t_max | 2.7 |
| `arrhenius_fit(T, k)` | 求 Ea 與 A | 2.8 |

`determine_order`、`isolation_kobs`、`arrhenius_fit` 內部都呼叫同一個 `linear_fit`，所以三種分析共用同一套最小平方法。

使用到的課程內容：函式與模組（Ch4）、list／tuple（Ch5）、dict 存放各級數的擬合結果（Ch6）、NumPy 陣列運算與 `np.random`、`np.linalg`（Ch7）、Matplotlib 子圖、直方圖、誤差棒（Ch8）。

---

## 6. 參考資料來源

1. 計算機程式課程講義 Ch4–Ch8（林祥泰老師，2025）
2. 課堂練習 Exam3practice（`linear_fit` 與 Arrhenius 擬合）
3. MIT OpenCourseWare 5.60 Thermodynamics & Kinetics, Lecture 29: Kinetics: Reaction Rates, Orders, Half Lives — https://ocw.mit.edu/courses/5-60-thermodynamics-kinetics-spring-2008/
4. Davidson College, Virtual Chemistry Experiments — Isolation Method — https://chm.davidson.edu/VCE/Kinetics/IsolationMethod.html
5. LibreTexts Chemistry, 4.03: Determining Rate Laws — https://chem.libretexts.org/Courses/University_of_Wisconsin_Oshkosh/Chem_370%3A_Physical_Chemistry_1_-_Thermodynamics_(Gutow)/04%3A_Reaction_Kinetics/4.03%3A_Determining_Rate_Laws
6. NumPy 文件：`numpy.linalg.lstsq`、`numpy.random.Generator.normal` — https://numpy.org/doc/stable/
7. AI 工具：Claude（Anthropic），使用方式詳見 `AI_USAGE.md`
