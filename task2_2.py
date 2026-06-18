"""
Многоканальная СМО с неограниченной очередью
Модель: M/M/k (потоки Пуассона, очередь не ограничена).
Условие стационарности: ρ = a/k < 1, где a = λ/μ.
"""

import math
import sys
sys.stdout.reconfigure(encoding="utf-8")

# Исходные данные
lam_day = 250   # интенсивность потока, заявок/сутки
t_min = 12    # среднее время обслуживания, мин
alpha_c = 3     # коэффициент затрат (у.е.·ч) в функции C(k)
n_q = 3     # для части 4: P(очередь ≤ n_q заявок)

# Перевод в часовые единицы
lam = lam_day / 24    # заявок/ч
mu = 60 / t_min      # заявок/ч (1 зав / (t_min/60) ч)
a = lam / mu        # приведённая нагрузка, Эрл


def mm_k_metrics(num_ch: int) -> dict | None:
    """
    Вычисление характеристик M/M/k с бесконечной очередью.
    Возвращает словарь с показателями или None при нестационарности.
    """
    rho = a / num_ch                    # загрузка одного канала
    if rho >= 1:
        return None                     # ряд расходится — система нестационарна

    # P_0 по формуле Эрланга C (вероятность пустой системы)
    sum_before_k = sum(a**i / math.factorial(i) for i in range(num_ch))
    erlang_c_denom = a**num_ch / (math.factorial(num_ch) * (1 - rho))
    P0 = 1 / (sum_before_k + erlang_c_denom)

    # Вероятность ожидания (формула Эрланга C)
    Pw = erlang_c_denom * P0

    # Среднее число заявок в очереди
    Lq = Pw * rho / (1 - rho)

    # Среднее время ожидания в очереди (теорема Литтла)
    Wq = Lq / lam

    # Среднее время пребывания в системе = ожидание + обслуживание
    W = Wq + 1 / mu

    # Среднее число заявок в системе
    L = lam * W

    return {"P0": P0, "Pw": Pw, "Lq": Lq, "Wq": Wq, "W": W, "L": L, "rho": rho}


def cost(num_ch: int) -> float:
    """
    Функция затрат C(k) = k/λ + α · W,
    где W — среднее время пребывания заявки в системе.
    Первое слагаемое — издержки на содержание каналов (на заявку),
    второе — потери от пребывания заявки в очереди и под обслуживанием.
    """
    res = mm_k_metrics(num_ch)
    if res is None:
        return float("inf")
    return num_ch / lam + alpha_c * res["W"]


def prob_queue_le_n(P0: float, num_ch: int, n_max: int) -> float:
    """
    P(число заявок в очереди ≤ n_max):
    суммируем P_i для i = 0 .. k + n_max.
    P_i для i > k: P_0 · (a^k / k!) · ρ^(i-k).
    """
    rho = a / num_ch
    # вероятности состояний 0..k
    probs = [P0 * a**i / math.factorial(i) for i in range(num_ch + 1)]
    # состояния k+1 .. k+n_max (очередь от 1 до n_max заявок)
    for j in range(1, n_max + 1):
        probs.append(P0 * a**num_ch / math.factorial(num_ch) * rho**j)
    return sum(probs)


def run():
    print("Многоканальная СМО с неограниченной очередью")
    print(f"\nИсходные данные: λ = {lam_day} зав/сут,  t = {t_min} мин,  "
          f"α = {alpha_c},  n = {n_q}")
    print(f"λ = {lam:.5f} зав/ч,  μ = {mu:.4f} зав/ч,  a = λ/μ = {a:.5f} Эрл")

    # 1. k_min из условия стационарности a / k < 1
    print("\n1: k_min при условии стационарности ρ = a/k < 1")
    # Наименьшее целое k > a
    k_min = int(math.floor(a)) + 1
    print(f"a = {a:.5f}  =>  k_min = {k_min}")

    res_kmin = mm_k_metrics(k_min)
    print(f"\nХарактеристики при k = k_min = {k_min}:")
    print(f"  ρ    = {res_kmin['rho']:.5f}")
    print(f"  P0   = {res_kmin['P0']:.5f}")
    print(f"  Pw   = {res_kmin['Pw']:.5f}  (вероятность ожидания)")
    rows = [
        ("Среднее число в очереди",    "Lq", res_kmin["Lq"],  "зав"),
        ("Среднее время ожидания",     "Wq", res_kmin["Wq"],  "ч"),
        ("Среднее время пребывания",   "W",  res_kmin["W"],   "ч"),
        ("Среднее число в системе",    "L",  res_kmin["L"],   "зав"),
    ]
    for name, sym, val, unit in rows:
        print(f"  {sym:<4} = {val:.5f} {unit}   ({name})")

    # 2. k_opt — минимум функции затрат C(k)
    print(f"\n2: k_opt — минимум C(k) = k/λ + α·W")
    print(f"  {'k':<5} {'C(k)':<14} {'W, ч'}")
    print(f"  {'-'*32}")

    C_opt, k_opt = float("inf"), k_min
    for kk in range(k_min, k_min + 12):
        res = mm_k_metrics(kk)
        if res is None:
            continue
        C_k = cost(kk)
        marker = " <-- min" if C_k < C_opt else ""
        if C_k < C_opt:
            C_opt, k_opt = C_k, kk
        print(f"  {kk:<5} {C_k:<14.5f} {res['W']:.5f}{marker}")

    print(f"\n  k_opt = {k_opt},  C(k_opt) = {C_opt:.5f}")

    # 3. Сравнение характеристик при k_min и k_opt
    print(f"\n3: сравнение k_min = {k_min} и k_opt = {k_opt}")
    header = f"  {'Показатель':<38} {'k_min':>10} {'k_opt':>10}"
    print(header)
    print(f"  {'-'*58}")
    r1, r2 = mm_k_metrics(k_min), mm_k_metrics(k_opt)
    for name, key in [("Загрузка канала ρ", "rho"),
                      ("Среднее число в очереди Lq", "Lq"),
                      ("Среднее время ожидания Wq, ч", "Wq"),
                      ("Среднее время пребывания W, ч", "W"),
                      ("Среднее число в системе L", "L")]:
        print(f"  {name:<38} {r1[key]:>10.5f} {r2[key]:>10.5f}")

    # 4. P(в очереди ≤ n_q заявок) при k_min
    print(f"\n4: P(очередь ≤ {n_q}) при k = k_min = {k_min}")
    p = prob_queue_le_n(res_kmin["P0"], k_min, n_q)
    print(f"  P(Lq ≤ {n_q}) = {p:.5f}")


if __name__ == "__main__":
    run()
