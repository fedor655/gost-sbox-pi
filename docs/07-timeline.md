# 7. Хронология и история с ISO

Почему вокруг этой таблицы случился скандал, если «всё было известно». Ответ:
ничего известно не было. Решает хронология.

## 7.1. Хронология

| когда | что |
|---|---|
| **2007** | S-блок синтезирован (по меморандуму разработчиков) |
| **июль 2012** | «Стрибог» становится ГОСТ Р 34.11-2012. Обоснования конструкции нет |
| **август 2013** | RFC 6986 |
| **2014** | AlTawy, Youssef, «Watch your Constants: Malicious Streebog» — коллизия при злонамеренных константах |
| **2015** | ТК26 публикует записку Рудского о происхождении **констант** |
| **июнь 2015** | «Кузнечик» становится ГОСТ Р 34.12-2015. Обоснования нет |
| **март 2016** | RFC 7801 |
| **май 2016** | Бирюков, Перрен, Удовенко находят **первую** декомпозицию S-блока (EUROCRYPT'16) |
| **март 2017** | Перрен, Удовенко — **вторая** декомпозиция, связь с BelT (ToSC 2016) |
| **сентябрь 2018** | ISO/IEC JTC1/SC27/WG2 N 1804 — меморандум разработчиков о S-блоке, под замечания на голосовании |
| **октябрь 2018** | «Стрибог» входит в ISO/IEC 10118-3 |
| **январь 2019** | Перрен, «Partitions in the S-Box of Streebog and Kuznyechik» — **третья**, самая короткая декомпозиция (TKlog) |
| **апрель 2019** | заседание ISO/IEC JTC1/SC27/WG2 — обсуждение, шестимесячный Study Period, FDIS отложен |
| **июль 2019** | доклад Перрена в CFRG: «Inconsistencies in the Claims of their Designers» |
| **итог** | поправка, добавлявшая «Кузнечик» в ISO/IEC 18033-3, **отменена** из-за истории с S-блоком |

Ключевое: объяснение появилось через одиннадцать лет после синтеза, через шесть
лет после стандартизации и **только после того**, как структуру нашли посторонние.

## 7.2. Что именно вызвало реакцию

### Контраст с AES

На заседании ISO Перрен показал страницу из описания Rijndael 1999 года, где
авторы **заранее**, до принятия стандарта, перечислили критерии выбора S-блока,
объяснили, почему взяли обращение в поле и зачем добавили аффинное преобразование,
и отдельным пунктом дали «описание процедуры выбора конкретного экземпляра».
Это норма отрасли с девяностых.

### Объяснение не сходится с объектом

Главный технический довод. На заседании Шишкина прямо спросили, как сэмплировали.
Из протокола (N 2016, 16.04.2019):

> «Stefan Kölbl and Tanja Lange asked if the S-box was chosen at random, then was
> that S-box discarded to choose the next one or was it tweaked from one choice to
> the next. **Vasily responded that the S-boxes were chosen independently at
> random.** Tanja asked how they sampled to choose the S-box. **Vasily said it was
> chosen one byte at a time and the properties such as permutation and fixed
> points was checked after all the samples were made. They stopped searching for
> better S-box when they were "exhausted".**»

Такая процедура — равномерная выборка подстановок с отбраковкой — **не может**
дать такую структуру. Измерено здесь: ни одна из 20 000 случайных подстановок не
дала даже одного «плоского» класса из 17; вероятность получить все 17 равна
`2⁻⁹¹⁰`.

### Прецедент Dual EC DRBG

Шишкин привёл довод, что было бы «dumb» класть уязвимость в алгоритм, которым
защищают собственную гостайну. Таня Ланге ответила, что США рекомендовали
Dual EC DRBG для государственного применения — и там закладка была. После 2013
года этот аргумент перестал работать для всех.

### Форма структуры

Структура внешне похожа на то, как выглядят искусственно заложенные лазейки
(сравнение с ePrint 2016/493). Не совпадает — см. [05-attacks.md](05-attacks.md) —
но сходство нервировало.

## 7.3. Что говорила российская сторона

Справедливости ради, доводы были не пустые.

> «**RU did not know of this construction** and that they have never hidden their
> design construction. At the time, it was not common to provide the initial
> values for the search algorithm, so they did not provide it.»

> «RU believes that for almost any S-box we can find a partition in the structure.
> Any partition is valuable because it provides implementation flexibility.
> A partition is of concern only if it leads to an attack.»

Григорий Маршалко задал вопрос о двойном стандарте: почему SHA-1 с готовой
коллизией спокойно стоит в стандартах, почему у MASH и MQ DRBG происхождение
неясное, у SHA-3 есть различители — и никто не поднимает шум.

Орр Данкельман — соавтор работ по 5-раундовому AES — отдельно сказал, что
закладку, по его мнению, туда не клали.

И признание, которое для разговора о доверии тяжелее всего:

> «Vasily responded that previous publications of Kuznyechik and Streebog inspired
> work by scientists in RU and that discovered properties in the S-box. **Had they
> known these properties, they would have changed the S-box. Vasily confirmed that
> he believes the S-box is sub-optimal.**»

## 7.4. Чем кончилось

Объявлен шестимесячный Study Period «Study Period on new results concerning
Streebog and Kuznyechik S-box», докладчики — Vasily Shishkin (RU) и Stephan Krenn
(AT). Один из вопросов периода:

> «Can you quantify the probability of obtaining the TKLog structure (see ePrint
> 2019/092) for the S-box? **Please specify your generation method for the
> S-box.**»

Ответ на этот вопрос публично не публиковался; документы WG2 закрыты. Поправка,
добавлявшая «Кузнечик» в ISO/IEC 18033-3, в итоге отменена. «Стрибог» успел войти
в ISO/IEC 10118-3 в октябре 2018 года, до публикации третьей декомпозиции.
