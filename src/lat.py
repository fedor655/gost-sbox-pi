"""
Последний отпечаток: таблица линейных аппроксимаций (LAT).
У TKlog в ней видна регулярная картина — проверяем численно.
"""
import numpy as np
from gost import PI

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def lat(sbox):
    s = np.asarray(sbox)
    T = np.zeros((256, 256), dtype=np.int32)
    popc = np.array([bin(i).count("1") & 1 for i in range(256)], dtype=np.int8)
    for b in range(256):
        f = popc[s & b].astype(np.int32)
        t = 1 - 2 * f
        step = 1
        while step < 256:
            t = t.reshape(-1, 2, step)
            a1, a2 = t[:, 0, :].copy(), t[:, 1, :].copy()
            t[:, 0, :], t[:, 1, :] = a1 + a2, a1 - a2
            t = t.reshape(-1)
            step *= 2
        T[:, b] = t
    return T


T = lat(PI)
A = np.abs(T)
p("=" * 78)
p("ТАБЛИЦА ЛИНЕЙНЫХ АППРОКСИМАЦИЙ pi")
p("=" * 78)
p(f"максимум |LAT| (кроме строки/столбца 0): {A[1:, 1:].max()}")
vals, cnts = np.unique(A[1:, 1:], return_counts=True)
p(f"встречающиеся значения |LAT|: {list(vals)}")
p(f"их количества:                {list(cnts)}")
p(f"доля нулей: {cnts[0]} из {A[1:,1:].size} = {100*cnts[0]/A[1:,1:].size:.2f} %")
p("")

rng = np.random.default_rng(7)
zs, mx = [], []
for _ in range(30):
    s = rng.permutation(256)
    Tr = np.abs(lat(s.tolist()))
    zs.append(int((Tr[1:, 1:] == 0).sum()))
    mx.append(int(Tr[1:, 1:].max()))
p(f"для 30 случайных подстановок: нулей в среднем {int(np.mean(zs))} "
  f"(у pi: {cnts[0]}), макс |LAT| в среднем {int(np.mean(mx))} (у pi: {A[1:,1:].max()})")
p("")

p("Все значения |LAT| у pi кратны:")
from math import gcd
g = 0
for v in vals:
    g = gcd(g, int(v))
p(f"  НОД всех значений = {g}")
p("")
p("число РАЗЛИЧНЫХ значений в LAT:")
p(f"  у pi: {len(vals)}")
dv = []
for _ in range(10):
    s = rng.permutation(256)
    dv.append(len(np.unique(np.abs(lat(s.tolist()))[1:, 1:])))
p(f"  у случайных: {dv}")
p("")
p("Вывод: спектр LAT у pi грубый и разреженный — значения редкие и кратные,")
p("тогда как у случайной подстановки спектр плотный. Это тот самый «узор»,")
p("по которому структуру заметили впервые в 2016 году.")

np.save("lat_pi.npy", T)
with open("out_lat.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
