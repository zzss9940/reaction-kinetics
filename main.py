"""
main.py — 反應動力學：反應模擬與反應級數判定程式
執行：python main.py，再依選單輸入編號
"""
import demo_part1
import demo_part2
import demo_part3
import demo_part4

MENU = {
    '1': ('單一反應物：Euler 模擬 + 反應級數判定', demo_part1.main),
    '2': ('雜訊分析：R² 法 vs RSS 法（蒙地卡羅）', demo_part2.main),
    '3': ('多反應物 A + B → C：初速率法、隔離法', demo_part3.main),
    '4': ('連續反應 A → B → C、Arrhenius 求活化能', demo_part4.main),
}


def main():
    while True:
        print('\n===== 反應動力學：反應模擬與反應級數判定程式 =====')
        for key, (name, _) in MENU.items():
            print(f'  {key}. {name}')
        print('  a. 全部執行')
        print('  q. 離開')
        choice = input('請輸入編號：').strip().lower()
        if choice == 'q':
            break
        elif choice == 'a':
            for name, func in MENU.values():
                print(f'\n----- {name} -----')
                func()
        elif choice in MENU:
            MENU[choice][1]()
        else:
            print('沒有這個選項，請重新輸入')


if __name__ == '__main__':
    main()
