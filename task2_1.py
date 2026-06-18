"""
Многоканальная СМО с отказами
Модель: M/M/k/k (потоки Пуассона, без очереди — отказ при занятости всех каналов).
Формула Эрланга B для вероятности отказа.
"""

import math
import sys
sys.stdout.reconfigure(encoding="utf-8")

# Исходные данные
alpha = 1.5   # среднее время обслуживания одной заявки
n = 48    # среднее число заявок в сутки
k = 5     # число каналов обслуживания


def erlang_b(a: float, num_ch: int) -> float:
    """
    Формула Эрланга B: вероятность потери (отказа).
    P_k = (a^k / k!) / sum_{i=0}^{k} (a^i / i!)
    где,
    a       — приведённая нагрузка (Эрл)
    num_ch  — число каналов
    """
    terms = [a**i / math.factorial(i) for i in range(num_ch + 1)]
    return terms[num_ch] / sum(terms)


def state_probs(a: float, num_ch: int) -> list:
    """Предельные вероятности состояний P_0 .. P_k для СМО с отказами."""
    terms = [a**i / math.factorial(i) for i in range(num_ch + 1)]
    s = sum(terms)
    return [t / s for t in terms]


def run():
    print("Многоканальная СМО с отказами")

    # Перевод суточных параметров в часовые
    lam = n / 24        # интенсивность потока заявок, заявок/ч
    mu = 1 / alpha     # интенсивность обслуживания,  заявок/ч
    a = lam / mu      # приведённая нагрузка (Эрланг) = λ · α

    print(f"\nИсходные данные: α = {alpha} ч,  n = {n} зав/сут,  k = {k}")
    print(f"λ = n / 24  = {lam:.5f} зав/ч")
    print(f"μ = 1 / α   = {mu:.5f} зав/ч")
    print(f"a = λ / μ   = {a:.5f} Эрл")

    # 1. Минимальное число каналов при Q ≥ 95 %
    print("\n1: минимальное k при Q ≥ 0.95")
    k_min = 1
    while True:
        Q_cur = 1 - erlang_b(a, k_min)
        if Q_cur >= 0.95:
            break
        k_min += 1

    Pk_min = erlang_b(a, k_min)
    print(f"k_min = {k_min}")
    print(f"  P_отк = {Pk_min:.5f}")
    print(f"  Q     = {1 - Pk_min:.5f}")

    # 2–3. Анализ при заданном k
    print(f"\n2–3: анализ при k = {k}")

    probs = state_probs(a, k)

    print("\nПредельные вероятности состояний:")
    for i, p in enumerate(probs):
        print(f"  P{i} = {p:.5f}")

    P_otk = probs[k]       # вероятность отказа (все k каналов заняты)
    Q = 1 - P_otk      # относительная пропускная способность
    A = lam * Q         # абсолютная пропускная способность, зав/ч
    k_bar = A / mu          # среднее число занятых каналов = A * α
    eta = k_bar / k       # коэффициент загрузки каналов

    print(f"\nОсновные характеристики:")
    print(f"  P_отк (вероятность отказа)              = {P_otk:.5f}")
    print(f"  Q     (относит. пропускная способность) = {Q:.5f}")
    print(f"  A     (абсолют. пропускная способность) = {A:.5f} зав/ч")
    print(f"  k_ср  (среднее число занятых каналов)   = {k_bar:.5f}")
    print(f"  η     (коэффициент загрузки каналов)    = {eta:.5f}")


if __name__ == "__main__":
    run()
