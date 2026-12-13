"""VII.9.5 а). Интегрирование функции, заданной таблицей."""

import csv
from math import fsum, prod, sqrt
from pathlib import Path

X = tuple(i / 4 for i in range(9))
Y = (1.000000, 0.989616, 0.958851, 0.908852, 0.841471,
     0.759188, 0.664997, 0.562278, 0.454649)
H = X[1] - X[0]


def rectangles(y, h):
    if (len(y) - 1) % 2:
        raise ValueError("Для средних прямоугольников нужно чётное число интервалов")
    # Для средних прямоугольников объединяем соседние интервалы попарно.
    return h * fsum(y[:-1]), h * fsum(y[1:]), 2 * h * fsum(y[1::2])


def trapezoid(y, h):
    return h * ((y[0] + y[-1]) / 2 + fsum(y[1:-1]))


def simpson(y, h):
    if (len(y) - 1) % 2:
        raise ValueError('Для формулы Симпсона нужно чётное число интервалов')
    return h / 3 * (y[0] + y[-1] + 4 * fsum(y[1::2]) + 2 * fsum(y[2:-1:2]))


def lagrange(t):
    """Значение интерполянта по всем девяти точкам таблицы."""
    return fsum(yi * prod((t - xj) / (xi - xj) for xj in X if xi != xj)
                for xi, yi in zip(X, Y))


def gauss(f, a, b, n):
    # Узлы и веса на [-1, 1]. Для ненулевых узлов используем симметрию.
    if n == 2:
        pairs = [(1 / sqrt(3), 1)]
    elif n == 3:
        pairs = [(0, 8 / 9), (sqrt(3 / 5), 5 / 9)]
    elif n == 4:
        pairs = [(sqrt((15 - 2 * sqrt(30)) / 35), (18 + sqrt(30)) / 36),
                 (sqrt((15 + 2 * sqrt(30)) / 35), (18 - sqrt(30)) / 36)]
    else:
        raise ValueError('Число узлов должно быть 2, 3 или 4')

    mid, half = (a + b) / 2, (b - a) / 2
    total = 0.0
    for node, weight in pairs:
        total += weight * f(mid + half * node)
        if node:
            total += weight * f(mid - half * node)
    return half * total


def integrate():
    left, right, middle = rectangles(Y, H)
    fine = trapezoid(Y, H)
    coarse = trapezoid(Y[::2], 2 * H)
    correction = (fine - coarse) / 3
    yield 'Левые прямоугольники', H, left
    yield 'Правые прямоугольники', H, right
    yield 'Средние прямоугольники', 2 * H, middle
    yield 'Трапеции', 2 * H, coarse
    yield 'Трапеции', H, fine
    yield 'Поправка Рунге', H, correction
    yield 'Трапеции после уточнения', H, fine + correction
    yield 'Симпсон', H, simpson(Y, H)
    for n in (2, 3, 4):
        yield f'Гаусс (n={n})', '', gauss(lagrange, X[0], X[-1], n)


if __name__ == '__main__':
    path = Path(__file__).with_name('results.csv')
    with path.open('w', encoding='utf-8', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['method', 'h', 'value'])
        print(f"{'Формула':26} {'Шаг':5} Значение")
        for name, step, value in integrate():
            writer.writerow([name, step, f'{value:.12f}'])
            print(f'{name:26} {str(step):5} {value:.12f}')
