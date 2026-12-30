"""
demo_part1.py — 第 1 部分示範：反應模擬 + 級數判定
執行：python demo_part1.py
"""
import numpy as np
import matplotlib.pyplot as plt
from kinetics import analytic, simulate_euler, determine_order

ORDER_NAME = {0: '0 級', 1: '1 級', 2: '2 級'}


def demo_simulation(n=1, k=0.1, A0=1.0, t_end=30, dt=0.5):
    """Euler 模擬 vs 解析解，並算出最大誤差"""
    t, A_num = simulate_euler(n, k, A0, t_end, dt)
    A_exact = analytic(n, k, A0, t)
    err = np.max(np.abs(A_num - A_exact))
    print(f'[模擬] n={n}, k={k}, [A]0={A0}, dt={dt}：Euler 與解析解最大誤差 = {err:.4e} M')
    return t, A_num, A_exact


def demo_order(n_true=2, k=0.1, A0=1.0):
    """用解析解產生「實驗數據」，再讓程式猜級數"""
    t = np.linspace(0, 30, 16)
    A = analytic(n_true, k, A0, t)
    best, res, ambiguous = determine_order(t, A, A0)
    print(f'\n[級數判定] 真實：{ORDER_NAME[n_true]}，k = {k}')
    for n in res:
        r = res[n]
        print(f'  假設 {ORDER_NAME[n]}：R² = {r["R2"]:.6f}，k = {r["k"]:.4f}')
    msg = '（數據不足以判定）' if ambiguous else ''
    print(f'  → 判定為 {ORDER_NAME[best]}，k = {res[best]["k"]:.4f}，'
          f'半衰期 = {res[best]["half_life"]:.2f} s {msg}')
    return t, A, best, res


def main():
    plt.rcParams['font.sans-serif'] = ['Noto Sans CJK TC', 'Noto Sans CJK JP', 'Microsoft JhengHei',
                                       'PingFang TC', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False

    t, A_num, A_exact = demo_simulation()
    td, Ad, best, res = demo_order()

    fig, ax = plt.subplots(2, 2, figsize=(10, 8))
    # (1) Euler vs 解析解
    ax[0, 0].plot(t, A_exact, 'k-', label='解析解')
    ax[0, 0].plot(t, A_num, 'r--', label='Euler 法')
    ax[0, 0].set_title('1 級反應：Euler 法 vs 解析解')
    ax[0, 0].set_xlabel('t (s)'); ax[0, 0].set_ylabel('[A] (M)'); ax[0, 0].legend()

    # (2)(3)(4) 三種線性圖
    ylab = {0: '[A] (M)', 1: 'ln[A]', 2: '1/[A] (1/M)'}
    yval = {0: Ad, 1: np.log(Ad), 2: 1 / Ad}
    pos = {0: (0, 1), 1: (1, 0), 2: (1, 1)}
    for n in (0, 1, 2):
        a_, b_ = res[n]['a'], res[n]['b']
        axn = ax[pos[n]]
        axn.plot(td, yval[n], 'ko', label='數據')
        axn.plot(td, a_ + b_ * td, 'b-', label='擬合直線')
        star = '  ← 最直' if n == best else ''
        axn.set_title(f'假設 {ORDER_NAME[n]}：R² = {res[n]["R2"]:.4f}{star}')
        axn.set_xlabel('t (s)'); axn.set_ylabel(ylab[n]); axn.legend()

    fig.tight_layout()
    fig.savefig('part1_result.png', dpi=120)
    print('\n圖已存成 part1_result.png')
    plt.show()


if __name__ == '__main__':
    main()
