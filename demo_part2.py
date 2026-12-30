"""
demo_part2.py — 第 2 部分示範：實驗數據有雜訊時，級數判定還準不準？
比較兩種判定方法：
  方法一 R²  ：比較三張線性圖的 R²（課本做法）
  方法二 RSS ：把擬合結果換回濃度，比較殘差平方和（本專題的改良）
執行：python demo_part2.py
"""
import numpy as np
import matplotlib.pyplot as plt
from kinetics import monte_carlo_order, add_noise, determine_order

ORDER_NAME = {0: '0 級', 1: '1 級', 2: '2 級'}
LEVELS = [0.0, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20]   # 雜訊 σ = level × [A]0
K, A0, TRIALS = 0.1, 1.0, 500
SEED_EXAMPLE = 4   # 挑一組 R² 法判錯、RSS 法判對的例子
COLORS = {0: 'tab:blue', 1: 'tab:orange', 2: 'tab:green'}


def main():
    plt.rcParams['font.sans-serif'] = ['Noto Sans CJK TC', 'Noto Sans CJK JP', 'Microsoft JhengHei',
                                       'PingFang TC', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False

    results = {}
    for method in ('R2', 'RSS'):
        for n in (0, 1, 2):
            t, A_true, summ = monte_carlo_order(n, K, A0, LEVELS, TRIALS,
                                                seed=n, method=method)
            results[(method, n)] = (t, A_true, summ)
            print(f'\n[{method}] 真實 {ORDER_NAME[n]}（k = {K}，每種雜訊重複 {TRIALS} 次）')
            print('  雜訊σ   判對率   無法判定   k 平均 ± 標準差')
            for lv in LEVELS:
                s = summ[lv]
                print(f'  {lv*100:4.0f}%   {s["accuracy"]*100:5.1f}%   {s["unsure"]*100:6.1f}%'
                      f'    {s["k_mean"]:.4f} ± {s["k_std"]:.4f}')

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))

    # (1) 判對率 vs 雜訊大小：虛線 = 方法一 R²，實線 = 方法二 RSS
    x = np.array(LEVELS) * 100
    for n in (0, 1, 2):
        for method, ls in (('R2', '--'), ('RSS', '-')):
            acc = [results[(method, n)][2][lv]['accuracy'] * 100 for lv in LEVELS]
            ax[0].plot(x, acc, ls, marker='o', color=COLORS[n],
                       label=f'{ORDER_NAME[n]}・{"R²" if method == "R2" else "RSS"}')
    ax[0].set_xlabel('雜訊 σ（% of [A]0）'); ax[0].set_ylabel('判對率 (%)')
    ax[0].set_title('判對率：虛線 R² 法、實線 RSS 法'); ax[0].set_ylim(0, 105)
    ax[0].legend(fontsize=8, ncol=2)

    # (2) 一組 5% 雜訊的 2 級數據：兩種方法各判成什麼
    rng = np.random.default_rng(SEED_EXAMPLE)
    t, A_true, _ = results[('RSS', 2)]
    A_meas = add_noise(A_true, 0.05, A0, rng)
    b1, _, _ = determine_order(t, A_meas, A0, method='R2')
    b2, _, _ = determine_order(t, A_meas, A0, method='RSS')
    ax[1].plot(t, A_true, 'k-', label='真實曲線（2 級）')
    ax[1].plot(t, A_meas, 'ro', label='有雜訊的量測值')
    ax[1].set_xlabel('t (s)'); ax[1].set_ylabel('[A] (M)')
    ax[1].set_title(f'5% 雜訊：R² 法判 {ORDER_NAME[b1]}、RSS 法判 {ORDER_NAME[b2]}')
    ax[1].legend()

    # (3) 5% 雜訊下，1 級反應算出的 k 分布（RSS 法判對的那些）
    k_all = results[('RSS', 1)][2][0.05]['k_all']
    ax[2].hist(k_all, bins=30, color='steelblue', edgecolor='white')
    ax[2].axvline(K, color='k', ls='--', label=f'真實 k = {K}')
    ax[2].set_xlabel('算出的 k (1/s)'); ax[2].set_ylabel('次數')
    ax[2].set_title(f'1 級・5% 雜訊：k = {np.mean(k_all):.4f} ± {np.std(k_all):.4f}')
    ax[2].legend()

    fig.tight_layout()
    fig.savefig('part2_noise.png', dpi=120)
    print('\n圖已存成 part2_noise.png')
    plt.show()


if __name__ == '__main__':
    main()
