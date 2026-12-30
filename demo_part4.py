"""
demo_part4.py — 第 4 部分示範：
  (1) 連續反應 A → B → C：Euler 模擬 vs 解析解，找出 [B] 最大的時間
  (2) Arrhenius：由不同溫度下的 k 求活化能 Ea（含雜訊）
執行：python demo_part4.py
"""
import numpy as np
import matplotlib.pyplot as plt
from kinetics import simulate_series, series_analytic, series_tmax, arrhenius_fit, R_GAS


def main():
    plt.rcParams['font.sans-serif'] = ['Noto Sans CJK TC', 'Noto Sans CJK JP', 'Microsoft JhengHei',
                                       'PingFang TC', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False
    rng = np.random.default_rng(3)

    # (1) 連續反應
    k1, k2, A0 = 0.3, 0.1, 1.0
    t, A, B, C = simulate_series(k1, k2, A0, 40, 0.01)
    Aa, Ba, Ca = series_analytic(k1, k2, A0, t)
    tmax, Bmax = series_tmax(k1, k2, A0)
    i = np.argmax(B)
    print(f'[連續反應] k1 = {k1}, k2 = {k2}')
    print(f'  解析解：t_max = {tmax:.3f} s，[B]max = {Bmax:.4f} M')
    print(f'  Euler ：t_max = {t[i]:.3f} s，[B]max = {B[i]:.4f} M')
    print(f'  Euler 與解析解 [B] 最大誤差 = {np.max(np.abs(B - Ba)):.2e} M')
    ratios = [0.2, 0.5, 2, 5]
    for r in ratios:
        tm, bm = series_tmax(k1, k1 * r, A0)
        print(f'  k2/k1 = {r}：t_max = {tm:.2f} s，[B]max = {bm:.3f} M')

    # (2) Arrhenius：真實 Ea = 50 kJ/mol、A = 1e7
    Ea_true, A_true = 50000, 1e7
    T = np.linspace(300, 400, 11)
    k_true = A_true * np.exp(-Ea_true / (R_GAS * T))
    Ea0, Ap0, R20 = arrhenius_fit(T, k_true)
    print(f'\n[Arrhenius・無雜訊] Ea = {Ea0/1000:.2f} kJ/mol，A = {Ap0:.3e}，R² = {R20:.6f}')
    levels = [0.0, 0.02, 0.05, 0.10, 0.20]       # k 的相對誤差
    Ea_mean, Ea_std = [], []
    for lv in levels:
        Eas = []
        for _ in range(500):
            k_meas = k_true * (1 + rng.normal(0, lv, size=len(T)))
            k_meas = np.maximum(k_meas, 1e-12)
            Eas.append(arrhenius_fit(T, k_meas)[0] / 1000)
        Ea_mean.append(np.mean(Eas)); Ea_std.append(np.std(Eas))
        print(f'[Arrhenius・k 誤差 {lv*100:.0f}%] Ea = {Ea_mean[-1]:.2f} ± {Ea_std[-1]:.2f} kJ/mol')
    k_one = k_true * (1 + rng.normal(0, 0.05, size=len(T)))
    Ea1, Ap1, R21 = arrhenius_fit(T, k_one)

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    ax[0].plot(t, Aa, 'k-', lw=1, label='解析解')
    ax[0].plot(t, Ba, 'k-', lw=1); ax[0].plot(t, Ca, 'k-', lw=1)
    ax[0].plot(t, A, '--', label='[A] Euler'); ax[0].plot(t, B, '--', label='[B] Euler')
    ax[0].plot(t, C, '--', label='[C] Euler')
    ax[0].plot(tmax, Bmax, 'r*', ms=14, label=f'[B]max：t = {tmax:.2f} s')
    ax[0].set_title(f'A → B → C（k1 = {k1}, k2 = {k2}）')
    ax[0].set_xlabel('t (s)'); ax[0].set_ylabel('濃度 (M)'); ax[0].legend(fontsize=8)

    x = 1000 / T
    a_fit = np.log(Ap1); b_fit = -Ea1 / R_GAS
    ax[1].plot(x, np.log(k_one), 'ko', label='5% 誤差的量測值')
    ax[1].plot(x, a_fit + b_fit / T, 'r-', label=f'擬合：Ea = {Ea1/1000:.1f} kJ/mol')
    ax[1].set_xlabel('1000/T (1/K)'); ax[1].set_ylabel('ln k')
    ax[1].set_title(f'Arrhenius 圖（R² = {R21:.4f}）'); ax[1].legend()

    ax[2].errorbar(np.array(levels) * 100, Ea_mean, yerr=Ea_std, fmt='o-', capsize=4)
    ax[2].axhline(Ea_true / 1000, color='gray', ls=':', label='真實 Ea = 50 kJ/mol')
    ax[2].set_xlabel('k 的量測誤差 (%)'); ax[2].set_ylabel('求出的 Ea (kJ/mol)')
    ax[2].set_title('k 誤差對 Ea 的影響（各 500 次）'); ax[2].legend()

    fig.tight_layout()
    fig.savefig('part4_series_arrhenius.png', dpi=120)
    print('\n圖已存成 part4_series_arrhenius.png')
    plt.show()


if __name__ == '__main__':
    main()
