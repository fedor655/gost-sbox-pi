# 4. Константы «Стрибога»: раскрыты полностью

У «Стрибога» есть 12 раундовых констант по 512 бит. В отличие от S-блока, их
происхождение задокументировано — и здесь оно воспроизведено до последнего байта.

## 4.1. Сначала — собственный анализ (`src/constants.py`)

До того как нашёлся документ, константы были проверены с нуля. Для этого
построено обратное преобразование `LPS⁻¹` (через обращение матрицы 8×8 над
`GF(2⁸)/0x11d`) и проверено на случайных данных.

**Связей между константами нет:**

```
прямые связи соседних констант (LPS, LPS⁻¹, S, L, P): НЕТ
C_j = LPS^k(C_1) при k < 200:                          НЕТ
связи через функцию сжатия g:                          НЕТ
```

**Статистика неотличима от случайной:**

```
средний вес Хэмминга: 258,2 из 512   (ожидание 256)
различных байтовых значений: 246 из 768 байт (ожидание 243)
нулевых байт: 0–1 на константу
```

**Прообразы не вырождаются.** Если «отматывать» константы назад через `LPS⁻¹`,
вес Хэмминга остаётся в районе 237–277, нулевых байт 0–2. Будь они образами
чего-то простого, при движении назад структура бы проступила. Не проступает.

То есть собственными силами происхождение не восстанавливается — ровно как
и у S-блока.

## 4.2. Документ: записка ТК26

**V. Rudskoy, «Note on Streebog constants origin», ТК26, 2015.**

Оригинальный хост `tc26.ru:4440` не отвечает, зеркало на 443 закрыто
файрволом, eprint за ботозащитой. Документ найден в **веб-архиве**:
`http://web.archive.org/web/20260729020645/https://tc26.ru/upload/medialibrary/efb/streebog_constants_eng%20Rudskoi.pdf`

Полный извлечённый текст: [sources/rudskoy-note-extracted.txt](sources/rudskoy-note-extracted.txt)

Зачем записка написана — сказано в первом же абзаце:

> «Recent paper by AlTawy and Youssef [1] devoted to cryptanalysis of the new
> Russian cryptographic hash standard … shows that a certain choice of randomly
> looking round constants for underlying block cipher of Streebog allows to mount
> a practical-time rebound attack on full Streebog-like hash function. <…>
> In order to remove suspicions on possible backdoors in Streebog, we provide the
> origin and the rationale for Streebog constants.»

Процедура:

> «During the development of Streebog it was decided to generate pseudorandom
> constants with Streebog-like hash function, which we denote Hinit, provided with
> 12 different natural language input messages. <…> Hinit function is almost equal
> to Streebog-512 … except two minor differences: round constants and the linear
> transformation L. **All constants of Hinit are zero vectors: Ci = 0⁵¹²**. Linear
> transformation L of Hinit is defined the same way as for H … but with different
> matrix Ainit. In turn **Ainit is obtained by reversing the columns order of
> matrix A**, e.g. the first row of A is 8e20faa72ba0b470 (in hexadecimal
> notation), thus the first row of Ainit is 0e2d05d4e55f0471.»

То есть `C_i = H_init(M_i)`.

## 4.3. Воспроизведение (`src/constants_reproduce.py`)

«Обращение порядка столбцов» матрицы `A` — это побитовый разворот каждой
64-битной строки. Проверено на приведённом в записке примере:

```
первая строка A     = 8e20faa72ba0b470
первая строка Ainit = 0e2d05d4e55f0471
в записке указано   = 0e2d05d4e55f0471
совпадает: ДА
```

Собрана `H_init` (Streebog-512 с нулевыми раундовыми константами и матрицей
`A_init`) и применена к двенадцати сообщениям из таблицы записки:

```
C1   СОВПАЛО
C2   СОВПАЛО
…
C12  СОВПАЛО

ИТОГ: 12 из 12 констант воспроизведены
```

## 4.4. Что это за сообщения

Байты текста в кодировке CP1251, записанные задом наперёд:

| | сообщение (hex) | расшифровка |
|---|---|---|
| C1 | `e2e5ede1e5f0c3` | Гребнев |
| C2 | `f7e8e2eef0e8ece8e4e0ebc220e9e5e3f0e5d1` | Сергей Владимирович |
| C3 | `f5f3ecc4` | Дмух |
| C4 | `f7e8e2eef0e4ede0f1eae5ebc020e9e5f0e4edc0` | Андрей Александрович |
| C5 | `ede8e3fbc4` | Дыгин |
| C6 | `f7e8e2eeebe9e0f5e8cc20f1e8ede5c4` | Денис Михайлович |
| C7 | `ede8f5fef2e0cc` | Матюхин |
| C8 | `f7e8e2eef0eef2eae8c220e9e8f0f2e8ecc4` | Дмитрий Викторович |
| C9 | `e9eeeaf1e4f3d0` | Рудской |
| C10 | `f7e8e2e5f0eee3c820f0e8ece8e4e0ebc2` | Владимир Игоревич |
| C11 | `ede8eaf8e8d8` | Шишкин |
| C12 | `f7e8e2e5e5f1eae5ebc020e9e8ebe8f1e0c2` | Василий Алексеевич |

Шесть человек, по две константы на каждого: фамилия и имя-отчество.
Рудской — автор самой записки. Шишкин — тот, кто через четыре года будет
отвечать за S-блок на заседании ISO.

В двенадцати раундовых константах государственного стандарта зашиты имена его
разработчиков. Безобидно — и, что важнее, **проверяемо**.

## 4.5. Контраст с S-блоком

Это главный вывод раздела.

| | константы | S-блок π |
|---|---|---|
| опубликован ли алгоритм получения | да, точно | нет |
| опубликованы ли входные данные | да, все 12 | нет |
| может ли посторонний воспроизвести | **да, до байта** | нет |
| когда объяснили | через год после атаки | через 6 лет, под голосование в ISO |
| что сказано | полная процедура | список критериев + «pseudo-random search» |

Разница объясняется просто: по константам был **конкретный рычаг**. АльТави и
Юссеф в 2014 году показали, что при злонамеренном выборе констант строится
коллизия для полных 12 раундов функции сжатия. Конкретный вопрос с конкретной
атакой на руках — и ответ пришёл через год, исчерпывающий.

По S-блоку такого рычага нет до сих пор: атаки нет. И объяснение получилось
совсем другого качества. Делали это одни и те же люди.
