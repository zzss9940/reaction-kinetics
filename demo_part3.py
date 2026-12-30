"""
demo_part3.py — 第 3 部分示範：多反應物 A + B → C，r = k[A]^a[B]^b
  (1) Euler 法模擬 [A]、[B]、[C]
  (2) 初速率法 + 多元線性回歸，一次求出 a、b、k（含雜訊比較）
  (3) 隔離法：B 大量過量 → 假一級，再由不同 [B]0 求 b
執行：python demo_part3.py
"""
import numpy as np
import matplotlib.pyplot as plt
from kinetics import (simulate_AB, initial_rate, fit_initial_rates,
                      isolation_kobs, linear_fit)

A_TRUE, B_TRUE, K_TRUE = 1, 2, 0.05      # 真實：對 A 一級、對 B 二級


def run_initial_rates(noise, rng):
    A0s, B0s, r0s = [], [], []
    for A0 in (0.5, 1.0, 2.0):
        for B0 in (0.5, 1.0, 2.0):
            A0s.append(A0); B0s.append(B0)
            r0s.append(initial_rate(A_TRUE, B_TRUE, K_TRUE, A0, B0,
                                    noise=noise, rng=rng))
    return fit_initial_rates(A0s, B0s, r0s)


def main():
    plt.rcParams['font.sans-serif'] = ['Noto Sans CJK TC', 'Noto Sans CJK JP', 'Microsoft JhengHei',
                                       'PingFang TC', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False
    rng = np.random.default_rng(1)

    # (1) 模擬
    t, A, B, C = simulate_AB(A_TRUE, B_TRUE, K_TRUE, 1.0, 1.5, 60, 0.01)

    # (2) 初速率法：9 組初濃度（3 × 3），無雜訊 + 有雜訊各做一次
    print(f'真實值：a = {A_TRUE}, b = {B_TRUE}, k = {K_TRUE}')
    k0, a0, b0 = run_initial_rates(0.0, rng)
    print(f'[初速率法・無雜訊]   a = {a0:.3f}, b = {b0:.3f}, k = {k0:.4f}')
    levels = [0.0, 0.002, 0.005, 0.01, 0.02]
    a_mean, a_std, b_mean, b_std = [], [], [], []
    for lv in levels:
        fits = np.array([run_initial_rates(lv, rng)[1:] for _ in range(300)])
        a_mean.append(np.mean(fits[:, 0])); a_std.append(np.std(fits[:, 0]))
        b_mean.append(np.mean(fits[:, 1])); b_std.append(np.std(fits[:, 1]))
        print(f'[初速率法・雜訊 {lv*100:.1f}%] a = {a_mean[-1]:.3f} ± {a_std[-1]:.3f}，'
              f'b = {b_mean[-1]:.3f} ± {b_std[-1]:.3f}')

    # (3) 隔離法：[A]0 = 0.01，[B]0 = 0.5, 1, 2, 4（都 ≥ 50 倍過量）
    B0s = np.array([0.5, 1.0, 2.0, 4.0])
    kobs = []
    for B0 in B0s:
        t_end = 3 / (K_TRUE * B0**B_TRUE)          # 大約反應到 95%
        n_A, k_obs = isolation_kobs(A_TRUE, B_TRUE, K_TRUE, 0.01, B0, t_end)
        kobs.append(k_obs)
        print(f'[隔離法] [B]0 = {B0}：判定對 A 為 {n_A} 級，k_obs = {k_obs:.4f}'
              f'（理論 k[B]0^b = {K_TRUE * B0**B_TRUE:.4f}）')
    kobs = np.array(kobs)
    # ln k_obs = ln k + b·ln[B]0 → 斜率就是 b
    lnk, b_iso, R2 = linear_fit(np.log(B0s), np.log(kobs))
    print(f'[隔離法] ln k_obs 對 ln[B]0：b = {b_iso:.3f}，k = {np.exp(lnk):.4f}，R² = {R2:.5f}')

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    ax[0].plot(t, A, label='[A]'); ax[0].plot(t, B, label='[B]'); ax[0].plot(t, C, label='[C]')
    ax[0].set_title('A + B → C（r = k[A][B]²）Euler 模擬')
    ax[0].set_xlabel('t (s)'); ax[0].set_ylabel('濃度 (M)'); ax[0].legend()

    x = np.array(levels) * 100
    ax[1].errorbar(x, a_mean, yerr=a_std, fmt='o-', capsize=4, label='a（真實 1）')
    ax[1].errorbar(x, b_mean, yerr=b_std, fmt='s-', capsize=4, label='b（真實 2）')
    ax[1].axhline(1, color='gray', ls=':'); ax[1].axhline(2, color='gray', ls=':')
    ax[1].set_xlabel('濃度量測雜訊 σ（% of [A]0）'); ax[1].set_ylabel('求出的級數')
    ax[1].set_title('初速率法：雜訊對 a、b 的影響（各 300 次）'); ax[1].legend()

    ax[2].plot(np.log(B0s), np.log(kobs), 'ko', label='隔離法實驗')
    xx = np.linspace(np.log(B0s[0]), np.log(B0s[-1]), 50)
    ax[2].plot(xx, lnk + b_iso * xx, 'r-', label=f'擬合：斜率 b = {b_iso:.3f}')
    ax[2].set_xlabel('ln[B]0'); ax[2].set_ylabel('ln k_obs')
    ax[2].set_title('隔離法：由 k_obs = k[B]0^b 求 b'); ax[2].legend()

    fig.tight_layout()
    fig.savefig('part3_multi.png', dpi=120)
    print('\n圖已存成 part3_multi.png')
    plt.show()


if __name__ == '__main__':
    main()
