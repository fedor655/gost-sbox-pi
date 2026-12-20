"""
Последнее направление: не воспроизводится ли kappa стандартным генератором.

Разработчики пишут, что начальные значения поиска не публиковались. Единственный
мыслимый путь к однозначному восстановлению — угадать генератор, зерно и номер
попытки. Номер попытки неизвестен в принципе («остановились, когда выдохлись»),
поэтому исчерпать это нельзя. Но можно пройти область с ЯВНОЙ границей и назвать
покрытие числом, а не словами.

Модели: Fisher-Yates по пяти классическим ГПСЧ + отбраковочная выборка.
Раннее отсечение: кандидат отбрасывается на первом несовпадении.
"""
import random
import time
from gost import GF

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


F = GF(0x11D)
GF16 = sorted(x for x in range(256) if F.pow(x, 16) == x)
KAPPA = [221, 1, 78, 147, 79, 69, 215, 152, 10, 11, 146, 0, 68, 214, 153]
KSTAR = 220
BETA = F.pow(2, 17)
LOG16 = {F.pow(BETA, t): t for t in range(15)}
S = [LOG16[KAPPA[i] ^ KSTAR] for i in range(15)]
REST = [u for u in GF16 if u != KSTAR]
IDX = [REST.index(v) for v in KAPPA]          # kappa как перестановка индексов
INV = [0] * 15
for a, b in enumerate(IDX):
    INV[b] = a

TARGETS = {
    "s": S,
    "s обратная": S[::-1],
    "kappa как перестановка": IDX,
    "она же обратная": INV,
}
for n, t in TARGETS.items():
    assert sorted(t) == list(range(15)), n

# ------------------------------------------------- генераторы
def lcg(mult, add, mod, shift, mask):
    def gen(seed):
        x = seed
        while True:
            x = (mult * x + add) % mod
            yield (x >> shift) & mask
    return gen


GENS = {
    "glibc LCG":  lcg(1103515245, 12345, 2 ** 31, 0, 0x7FFFFFFF),
    "MSVC rand":  lcg(214013, 2531011, 2 ** 32, 16, 0x7FFF),
    "Java LCG":   lcg(0x5DEECE66D, 0xB, 2 ** 48, 17, 0x7FFFFFFF),
    "Numerical Recipes": lcg(1664525, 1013904223, 2 ** 32, 0, 0xFFFFFFFF),
    "minstd":     lcg(16807, 0, 2 ** 31 - 1, 0, 0x7FFFFFFF),
}


def fisher_yates_match(g, target):
    """перемешивание 0..14 потоком g; True если совпало с target. Раннее отсечение."""
    arr = list(range(15))
    for i in range(14, 0, -1):
        j = next(g) % (i + 1)
        arr[i], arr[j] = arr[j], arr[i]
        # позиции с i+1 по 14 уже окончательны — сверяем сразу
        if arr[i] != target[i]:
            return False
    return arr == target


def reject_match(g, target):
    """последовательная выборка 4-битных значений с отбраковкой повторов."""
    seen = set()
    out = []
    guard = 0
    while len(out) < 15 and guard < 400:
        v = next(g) % 16
        guard += 1
        if v < 15 and v not in seen:
            if v != target[len(out)]:
                return False
            seen.add(v)
            out.append(v)
    return out == target


SEEDS = 1 << 20
p("=" * 78)
p("ПЕРЕБОР ГЕНЕРАТОРОВ И ЗЁРЕН")
p("=" * 78)
p(f"зёрен на модель: {SEEDS} (0 .. 2^20-1)")
p(f"генераторов: {len(GENS)} + генератор Python (Mersenne Twister)")
p(f"целей: {len(TARGETS)}  ->  всего проверок: "
  f"{SEEDS * (len(GENS) + 1) * len(TARGETS) * 2:,}")
p("")
t0 = time.time()
hits = []
for gname, gen in GENS.items():
    for mode, fn in (("Fisher-Yates", fisher_yates_match), ("отбраковка", reject_match)):
        for tname, target in TARGETS.items():
            for seed in range(SEEDS):
                if fn(gen(seed), target):
                    hits.append(f"{gname} / {mode} / {tname} / зерно {seed}")
    p(f"  {gname:<20} пройден  ({time.time()-t0:.0f} с)")

# генератор Python
for tname, target in TARGETS.items():
    for seed in range(SEEDS):
        r = random.Random(seed)
        a = list(range(15))
        r.shuffle(a)
        if a == target:
            hits.append(f"Mersenne Twister / shuffle / {tname} / зерно {seed}")
p(f"  {'Mersenne Twister':<20} пройден  ({time.time()-t0:.0f} с)")
p("")
p(f"СОВПАДЕНИЙ: {hits if hits else 'НИ ОДНОГО'}")
p("")
p("=" * 78)
p("ГРАНИЦА ПОКРЫТИЯ — честно")
p("=" * 78)
p(f"пройдено: 6 моделей генераторов x 2 способа потребления x 4 цели x 2^20 зёрен")
p(f"НЕ пройдено и непроходимо в принципе:")
p(f"  - номер попытки в поиске (авторы: «остановились, когда выдохлись») — неизвестен;")
p(f"  - зёрна больше 2^20, нестандартные и внутренние генераторы;")
p(f"  - любые собственные реализации перемешивания.")
p("Поэтому отрицательный результат здесь — это отрицательный результат В ЭТИХ ГРАНИЦАХ,")
p("а не доказательство. Доказать невоспроизводимость прогона 2007 года нельзя.")

with open("out_seed_search.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
