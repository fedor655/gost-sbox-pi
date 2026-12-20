# 8. Первоисточники

Все документы, на которые опирается разбор, с указанием, что получено дословно,
а что — через вторичные источники.

---

## 8.1. Стандарты и RFC (проверены вычислением)

| документ | как использован | статус |
|---|---|---|
| **ГОСТ Р 34.12-2015** («Кузнечик»), приложение А | тестовые векторы шифрования, расшифрования, раундовые ключи, промежуточные `R`/`L` | все сошлись |
| **RFC 6986** (ГОСТ Р 34.11-2012, «Стрибог») | матрица `A` (64 константы), τ, π, 12 констант `C`, IV, векторы M1/M2 | все 4 вектора сошлись |
| **RFC 8891** (ГОСТ Р 34.12-2015, «Магма») | восемь 4-битных S-блоков, определения `t` и `g`, тестовые векторы | сошлись |
| **RFC 5831** (ГОСТ Р 34.11-94) | полное описание, S-блоки тестового набора, два вектора | оба сошлись |
| **RFC 7836**, приложение C | S-блоки `id-tc26-gost-28147-param-Z` | совпадают с «Магмой» |
| **RFC 4357**, раздел 11.1 | S-блоки `id-Gost28147-89-CryptoPro-A-ParamSet` | получены |
| **СТБ 34.101.31** (BelT) | таблица `H` — из исходника спецификации `bcrypto/belt`, `spec/061Block.tex` | контрольное значение `H(0xA2)=9B` сошлось |

Официальный PDF СТБ получить не удалось (ошибка сертификата на `apmi.bsu.by`).

---

## 8.2. Меморандум разработчиков о S-блоке

**ISO/IEC JTC 1/SC 27/WG 2 N 1804, «A Memo on Kuznyechik S-Box», 27.09.2018.**
Source: Project Editor **Vasily Shishkin**, Project Co-editor **Grigory Marshalko**.
PDF: `https://cdn.virgilsecurity.com/assets/docs/memo-on-kuznyechik-s-box.pdf`

> «The only transformation used in Kuznyechik which origin may be questioned is
> the S-box π. This S-box was chosen from Streebog hash-function and it was
> synthesized in 2007. Note that through many years of cryptanalysis no weakness
> of this S-box was found. **The S-box π was obtained by pseudo-random search**
> and the following properties were taken into account.»

Пять критериев: разностная характеристика → минимум; линейная → минимум; степень
нелинейности `λ_π`, `λ_{π⁻¹}` → максимум (7); `r_k`, k ∈ {2,3} → минимум;
неподвижных точек быть не должно.

Заявленные значения:

> «1. p_π = 8/128; 2. δ_π = 28/256; 3. λ_π = λ_{π⁻¹} = 7; 4. r_k, k ∈ 2,3 …
> equal to (correspondingly) 0 and 441; 5. π has no fixed points.»

> «**No secret structure was enforced during construction of the S-box.** At the
> same time, it is obvious that for any transformation a lot of representations
> are possible (see, for example, a lot of AES S-box representations).»

Проверка всех пяти: [02-criteria.md](02-criteria.md).

---

## 8.3. Отчёт о заседании ISO

**ISO/IEC JTC 1/SC 27/WG 2 N 2016, «Meeting Report for the Discussion on
Kuznyechik and Streebog», 16.04.2019.** Председатель Hirotaka Yoshida,
со-председатель Jonathan Hammell.
PDF: `https://cdn.virgilsecurity.com/assets/docs/meeting-report-for-the-discussion-on-kuznyechik-and-streebog.pdf`

Ответ разработчиков:

> «Vasily Shishkin (RU) responded on behalf of RU and the design team for the
> algorithms. <…> **RU did not know of this construction** and that they have
> never hidden their design construction. **At the time, it was not common to
> provide the initial values for the search algorithm, so they did not provide
> it.**»

Описание процедуры поиска:

> «Stefan Kölbl and Tanja Lange asked if the S-box was chosen at random, then was
> that S-box discarded to choose the next one or was it tweaked from one choice to
> the next. **Vasily responded that the S-boxes were chosen independently at
> random.** Tanja asked how they sampled to choose the S-box. **Vasily said it was
> chosen one byte at a time and the properties such as permutation and fixed
> points was checked after all the samples were made. They stopped searching for
> better S-box when they were "exhausted".**»

Признание:

> «Had they known these properties, they would have changed the S-box. Vasily
> confirmed that he believes the S-box is sub-optimal.»

Вопрос Study Period:

> «Can you quantify the probability of obtaining the TKLog structure (see ePrint
> 2019/092) for the S-box? **Please specify your generation method for the
> S-box.**»

---

## 8.4. Записка о происхождении констант

**V. Rudskoy, «Note on Streebog constants origin», ТК26, 2015.**
Страница: https://tc26.ru/en/events/publications/note-on-streebog-constants-origin-1.html
PDF (оригинальный хост не отвечает, получено из веб-архива):
`http://web.archive.org/web/20260729020645/https://tc26.ru/upload/medialibrary/efb/streebog_constants_eng%20Rudskoi.pdf`

Полный извлечённый текст: [sources/rudskoy-note-extracted.txt](sources/rudskoy-note-extracted.txt)

> «During the development of Streebog it was decided to generate pseudorandom
> constants with Streebog-like hash function, which we denote Hinit, provided with
> 12 different natural language input messages. <…> **All constants of Hinit are
> zero vectors: Ci = 0⁵¹²**. <…> **Ainit is obtained by reversing the columns order
> of matrix A**, e.g. the first row of A is 8e20faa72ba0b470, thus the first row
> of Ainit is 0e2d05d4e55f0471.»

Воспроизведение: [04-constants.md](04-constants.md), 12 из 12.

---

## 8.5. Научные работы

| работа | что в ней |
|---|---|
| Biryukov, Perrin, Udovenko, «Reverse-Engineering the S-Box of Streebog, Kuznyechik and STRIBOBr1», EUROCRYPT 2016, [ePrint 2016/071](https://eprint.iacr.org/2016/071) | первая декомпозиция |
| Perrin, Udovenko, «Exponential S-Boxes: a Link Between the S-Boxes of BelT and Kuznyechik/Streebog», ToSC 2016 | вторая декомпозиция, связь с BelT |
| Perrin, «Partitions in the S-Box of Streebog and Kuznyechik», FSE 2019, [ePrint 2019/092](https://eprint.iacr.org/2019/092) | **TKlog** — третья и самая короткая |
| AlTawy, Youssef, «Watch your Constants: Malicious Streebog», [ePrint 2014/879](https://eprint.iacr.org/2014/879) | коллизия при злонамеренных константах; повод для записки Рудского |
| Perrin, Bonnetain, «Russian Style (Lack of) Randomness», SSTIC 2019 | обзор |
| Perrin, «Streebog and Kuznyechik: Inconsistencies in the Claims of their Designers», [IETF CFRG, 105](https://datatracker.ietf.org/meeting/105/materials/slides-105-cfrg-streebog-and-kuznyechik-00.pdf) | доклад, сравнение с AES, формула TKlog |
| Kazymyrov, Kazymyrova, «Algebraic Aspects of the Russian Hash Standard GOST R 34.11-2012», CTCrypt 2013 | представление линейного слоя над `GF(2⁸)` |
| Fomin, «New classes of 8-bit permutations based on a butterfly structure», CTCrypt 2018 | упоминается в протоколе ISO |

Из абстракта Перрена (FSE 2019), дословно:

> «The 2m-bit permutations of this type have a very strong algebraic structure:
> they map multiplicative cosets of the subfield F*₂ₘ to additive cosets of F₂ₘ.
> Furthermore, the function relating each multiplicative coset to the
> corresponding additive coset is always essentially the same.»

Это в точности то, что здесь получено независимо: см. [01-structure.md](01-structure.md).

Формула TKlog, как она приведена на слайдах CFRG:

```
π(0)                = κ(0)
π((α^(2^m+1))^j)    = κ(2^m − j),                     1 ≤ j ≤ 2^m − 1
π(α^(i+(2^m+1)j))   = κ(2^m − i) ⊕ (α^(2^m+1))^s(j),  0 < i, 0 ≤ j < 2^m − 1
```

В этой записи свободный объект — функция `s`, то есть ровно то, что в наших
обозначениях `κ(i) ⊕ κ* = β^{s(i)}`. Дополнение, полученное здесь: в случае
стандартной π перестановка `κ` из формулы Перрена оказывается **линейной**
(это наше `T`), и свободна только `s`.

---

## 8.6. Чего получить не удалось

- Ответ российской стороны на Study Period ISO (2019–2020) — документы WG2 закрыты.
- Комментарии к обсуждению на Habr — хост не отвечал.
- PDF-файлы с eprint.iacr.org — сайт закрыт ботозащитой, обходить которую нельзя;
  абстракты читались через браузер.
- Официальный PDF СТБ 34.101.31 — ошибка проверки сертификата.
