# 1. Исходная математическая модель данных

## 1.1. Матрица сходств терминов и тем

Приложение не обучает тематическую модель и не вычисляет эмбеддинги. Оно работает с уже рассчитанной таблицей сходств терминов с центроидами тематической модели.

Пусть задан словарь терминов:

![W=\{w_1,w_2,\ldots,w_N\}](https://latex.codecogs.com/svg.latex?W%3D%5C%7Bw_1%2Cw_2%2C%5Cldots%2Cw_N%5C%7D)

и множество тематических осей:

![T=\{1,2,\ldots,K\}](https://latex.codecogs.com/svg.latex?T%3D%5C%7B1%2C2%2C%5Cldots%2CK%5C%7D)

В исходной версии данных ![K=10](https://latex.codecogs.com/svg.latex?K%3D10), но в актуальной логике приложения число тематик определяется числом столбцов `sim_k` во входном файле.

Каждому термину ![w_i](https://latex.codecogs.com/svg.latex?w_i) соответствует вектор сходств:

![\mathbf{s}_i=(s_{i1},s_{i2},\ldots,s_{iK})](https://latex.codecogs.com/svg.latex?%5Cmathbf%7Bs%7D_i%3D(s_%7Bi1%7D%2Cs_%7Bi2%7D%2C%5Cldots%2Cs_%7BiK%7D))

где

![s_{ik}=\operatorname{sim}(w_i,z_k)](https://latex.codecogs.com/svg.latex?s_%7Bik%7D%3D%5Coperatorname%7Bsim%7D(w_i%2Cz_k))

— косинусная близость термина ![w_i](https://latex.codecogs.com/svg.latex?w_i) к центроиду темы ![k](https://latex.codecogs.com/svg.latex?k).

В терминах CSV:

![s_{ik}=\texttt{sim\_k}](https://latex.codecogs.com/svg.latex?s_%7Bik%7D%3D%5Ctexttt%7Bsim%5C_k%7D)

Обычно косинусное сходство определяется как:

![\operatorname{sim}(w_i,z_k)=\frac{\mathbf{v}_i\cdot\mathbf{z}_k}{\|\mathbf{v}_i\|\|\mathbf{z}_k\|}](https://latex.codecogs.com/svg.latex?%5Coperatorname%7Bsim%7D(w_i%2Cz_k)%3D%5Cfrac%7B%5Cmathbf%7Bv%7D_i%5Ccdot%5Cmathbf%7Bz%7D_k%7D%7B%5C%7C%5Cmathbf%7Bv%7D_i%5C%7C%5C%7C%5Cmathbf%7Bz%7D_k%5C%7C%7D)

где ![\mathbf{v}_i](https://latex.codecogs.com/svg.latex?%5Cmathbf%7Bv%7D_i) — вектор термина, ![\mathbf{z}_k](https://latex.codecogs.com/svg.latex?%5Cmathbf%7Bz%7D_k) — вектор центроида темы.

В приложении эти значения уже заданы во входной таблице; расчёт начинается с анализа вектора ![\mathbf{s}_i](https://latex.codecogs.com/svg.latex?%5Cmathbf%7Bs%7D_i).

---

## 1.2. Активные тематические оси

В версии с переменным числом тем приложение различает:

- ![K_0](https://latex.codecogs.com/svg.latex?K_0) — число тематических осей, обнаруженных во входном файле;
- ![K](https://latex.codecogs.com/svg.latex?K) — число активных осей, выбранных пользователем.

Если входной файл содержит столбцы:

![\texttt{sim\_1},\texttt{sim\_2},\ldots,\texttt{sim\_{K_0}}](https://latex.codecogs.com/svg.latex?%5Ctexttt%7Bsim%5C_1%7D%2C%5Ctexttt%7Bsim%5C_2%7D%2C%5Cldots%2C%5Ctexttt%7Bsim%5C_%7BK_0%7D%7D)

то пользователь может выбрать подмножество активных осей:

![A\subseteq \{1,\ldots,K_0\},\qquad K=|A|](https://latex.codecogs.com/svg.latex?A%5Csubseteq%20%5C%7B1%2C%5Cldots%2CK_0%5C%7D%2C%5Cqquad%20K%3D%7CA%7C)

Все дальнейшие расчёты выполняются по активному вектору:

![\mathbf{s}_i^{A}=(s_{ik})_{k\in A}](https://latex.codecogs.com/svg.latex?%5Cmathbf%7Bs%7D_i%5E%7BA%7D%3D(s_%7Bik%7D)_%7Bk%5Cin%20A%7D)

При изменении набора активных осей пересчитываются:

- ![S_{\max}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D);
- ![S_2](https://latex.codecogs.com/svg.latex?S_2);
- зазор ![\delta](https://latex.codecogs.com/svg.latex?%5Cdelta);
- основная тема;
- вторая тема;
- пороги;
- классы;
- индексы поля;
- графики и таблицы.

---

# 2. Основные производные величины термина

## 2.1. Максимальное сходство

Для каждого термина вычисляется максимальное сходство с тематическими центроидами:

![S_{\max}(w_i)=\max_{k\in A}s_{ik}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D(w_i)%3D%5Cmax_%7Bk%5Cin%20A%7Ds_%7Bik%7D)

Основная тематическая ось:

![k_1(i)=\arg\max_{k\in A}s_{ik}](https://latex.codecogs.com/svg.latex?k_1(i)%3D%5Carg%5Cmax_%7Bk%5Cin%20A%7Ds_%7Bik%7D)

В приложении это соответствует полю:

![\texttt{topic\_primary}=k_1(i)](https://latex.codecogs.com/svg.latex?%5Ctexttt%7Btopic%5C_primary%7D%3Dk_1(i))

Если пользователь отключает часть осей, ![k_1(i)](https://latex.codecogs.com/svg.latex?k_1(i)) определяется только среди активных осей.

---

## 2.2. Второе сходство

Второе по величине сходство:

![S_2(w_i)=\max_{\substack{k\in A\\k\neq k_1(i)}}s_{ik}](https://latex.codecogs.com/svg.latex?S_2(w_i)%3D%5Cmax_%7B%5Csubstack%7Bk%5Cin%20A%5C%5Ck%5Cneq%20k_1(i)%7D%7Ds_%7Bik%7D)

Соответствующая вторая ось:

![k_2(i)=\arg\max_{\substack{k\in A\\k\neq k_1(i)}}s_{ik}](https://latex.codecogs.com/svg.latex?k_2(i)%3D%5Carg%5Cmax_%7B%5Csubstack%7Bk%5Cin%20A%5C%5Ck%5Cneq%20k_1(i)%7D%7Ds_%7Bik%7D)

Эта величина нужна для оценки неоднозначности термина: если второе сходство близко к максимальному, термин связан не с одной темой, а с несколькими.

---

## 2.3. Зазор доминирования

Зазор между первым и вторым сходством:

![\delta_i=S_{\max}(w_i)-S_2(w_i)](https://latex.codecogs.com/svg.latex?%5Cdelta_i%3DS_%7B%5Cmax%7D(w_i)-S_2(w_i))

В приложении это поле:

![\texttt{gap}=\delta_i](https://latex.codecogs.com/svg.latex?%5Ctexttt%7Bgap%7D%3D%5Cdelta_i)

Интерпретация:

- большое ![\delta_i](https://latex.codecogs.com/svg.latex?%5Cdelta_i) — термин хорошо отделяет основную тему от ближайшей альтернативы;
- малое ![\delta_i](https://latex.codecogs.com/svg.latex?%5Cdelta_i) — термин находится между темами и может быть мостом или плоским элементом поля.

---

## 2.4. Удалённость от центроида

Для радиальных визуализаций используется величина:

![d_i=1-S_{\max}(w_i)](https://latex.codecogs.com/svg.latex?d_i%3D1-S_%7B%5Cmax%7D(w_i))

Она интерпретируется как удалённость термина от центроида основной темы.

В приложении это поле:

![\texttt{dist}=1-S_{\max}](https://latex.codecogs.com/svg.latex?%5Ctexttt%7Bdist%7D%3D1-S_%7B%5Cmax%7D)

Чем больше ![S_{\max}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D), тем ближе термин к центру поля.

---

## 2.5. Число осей выше порога моста

Для анализа мостов вычисляется:

![n_{\text{high}}(w_i)=\sum_{k\in A}\mathbf{1}(s_{ik}\geq \theta_{\text{mult}})](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bhigh%7D%7D(w_i)%3D%5Csum_%7Bk%5Cin%20A%7D%5Cmathbf%7B1%7D(s_%7Bik%7D%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bmult%7D%7D))

где ![\theta_{\text{mult}}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmult%7D%7D) — порог моста.

В приложении:

![\texttt{n\_high}=n_{\text{high}}](https://latex.codecogs.com/svg.latex?%5Ctexttt%7Bn%5C_high%7D%3Dn_%7B%5Ctext%7Bhigh%7D%7D)

По умолчанию:

![\theta_{\text{mult}}=0.45,\qquad n_{\text{mult}}=2](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%3D0.45%2C%5Cqquad%20n_%7B%5Ctext%7Bmult%7D%7D%3D2)

Термин считается мостом, если:

![n_{\text{high}}(w_i)\geq n_{\text{mult}}](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bhigh%7D%7D(w_i)%5Cgeq%20n_%7B%5Ctext%7Bmult%7D%7D)

---

# 3. Пороговая модель функциональной разметки

## 3.1. Основные пороги

В приложении используются следующие пороги:

| Порог | Обозначение | Значение по умолчанию | Смысл |
|---|---:|---:|---|
| Нижняя граница шума | ![\theta_{\text{low}}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Blow%7D%7D) | 0.35 | ниже неё термин считается шумом |
| Порог моста | ![\theta_{\text{mult}}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmult%7D%7D) | 0.45 | сходство, начиная с которого ось считается значимой |
| Порог доминирования | ![\delta_{12}](https://latex.codecogs.com/svg.latex?%5Cdelta_%7B12%7D) | 0.03 | минимальный зазор между первой и второй темой |
| Верхний квантиль | ![\alpha_C](https://latex.codecogs.com/svg.latex?%5Calpha_C) | 0.90 | задаёт уровень ядра |
| Нижний квантиль | ![\alpha_P](https://latex.codecogs.com/svg.latex?%5Calpha_P) | 0.70 | задаёт уровень периферии |
| Число осей для моста | ![n_{\text{mult}}](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bmult%7D%7D) | 2 | минимальное число осей выше порога моста |

---

## 3.2. Адаптивные пороги

Для каждой темы ![k](https://latex.codecogs.com/svg.latex?k) вычисляются два адаптивных порога:

![\theta_{\text{high},k},\qquad \theta_{\text{med},k}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck%7D%2C%5Cqquad%20%5Ctheta_%7B%5Ctext%7Bmed%7D%2Ck%7D)

Они задаются через квантили распределения сходств.

В базовом режиме FMarkup:

![\theta_{\text{high},k}=Q_{\alpha_C}\{s_{ik}:i=1,\ldots,N\}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck%7D%3DQ_%7B%5Calpha_C%7D%5C%7Bs_%7Bik%7D%3Ai%3D1%2C%5Cldots%2CN%5C%7D)

![\theta_{\text{med},k}=Q_{\alpha_P}\{s_{ik}:i=1,\ldots,N\}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmed%7D%2Ck%7D%3DQ_%7B%5Calpha_P%7D%5C%7Bs_%7Bik%7D%3Ai%3D1%2C%5Cldots%2CN%5C%7D)

То есть распределение берётся по столбцу `sim_k` для всех терминов словаря.

По умолчанию:

![\alpha_C=0.90,\qquad \alpha_P=0.70](https://latex.codecogs.com/svg.latex?%5Calpha_C%3D0.90%2C%5Cqquad%20%5Calpha_P%3D0.70)

---

## 3.3. Вычисление квантиля

Пусть есть выборка:

![X=\{x_1,\ldots,x_N\}](https://latex.codecogs.com/svg.latex?X%3D%5C%7Bx_1%2C%5Cldots%2Cx_N%5C%7D)

После сортировки:

![x_{(0)}\leq x_{(1)}\leq \ldots \leq x_{(N-1)}](https://latex.codecogs.com/svg.latex?x_%7B(0)%7D%5Cleq%20x_%7B(1)%7D%5Cleq%20%5Cldots%20%5Cleq%20x_%7B(N-1)%7D)

Для квантиля ![q\in[0,1]](https://latex.codecogs.com/svg.latex?q%5Cin%5B0%2C1%5D) приложение использует линейную интерполяцию:

![p=(N-1)q](https://latex.codecogs.com/svg.latex?p%3D(N-1)q)

![j=\lfloor p\rfloor,\qquad h=\lceil p\rceil](https://latex.codecogs.com/svg.latex?j%3D%5Clfloor%20p%5Crfloor%2C%5Cqquad%20h%3D%5Clceil%20p%5Crceil)

![Q_q(X)=x_{(j)}+(p-j)(x_{(h)}-x_{(j)})](https://latex.codecogs.com/svg.latex?Q_q(X)%3Dx_%7B(j)%7D%2B(p-j)(x_%7B(h)%7D-x_%7B(j)%7D))

Если ![j=h](https://latex.codecogs.com/svg.latex?j%3Dh), то:

![Q_q(X)=x_{(j)}](https://latex.codecogs.com/svg.latex?Q_q(X)%3Dx_%7B(j)%7D)

---

## 3.4. Альтернативная база порогов: только термины темы

В приложении есть второй режим расчёта порогов:

![\theta_{\text{high},k}=Q_{\alpha_C}\{S_{\max}(w_i): k_1(i)=k\}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck%7D%3DQ_%7B%5Calpha_C%7D%5C%7BS_%7B%5Cmax%7D(w_i)%3Ak_1(i)%3Dk%5C%7D)

![\theta_{\text{med},k}=Q_{\alpha_P}\{S_{\max}(w_i): k_1(i)=k\}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmed%7D%2Ck%7D%3DQ_%7B%5Calpha_P%7D%5C%7BS_%7B%5Cmax%7D(w_i)%3Ak_1(i)%3Dk%5C%7D)

То есть квантили считаются не по всему столбцу `sim_k`, а только по максимальным сходствам терминов, уже отнесённых к теме ![k](https://latex.codecogs.com/svg.latex?k).

Этот режим важен методически, потому что он обычно завышает ![\theta_{\text{high}}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D) и может привести к схлопыванию зоны subCORE.

---

# 4. Функциональные классы терминов

## 4.1. Базовые классы FMarkup

В исходной методике используются классы:

1. CORE — ядро;
2. PERIPH — периферия;
3. MULTI / MULT — мост;
4. NOISE — шум;
5. UNASSIGNED — неопределённый статус.

Базовая последовательность проверок:

1. NOISE;
2. MULTI;
3. CORE;
4. PERIPH;
5. UNASSIGNED.

---

## 4.2. Шум

Термин относится к шуму, если:

![S_{\max}(w_i)<\theta_{\text{low}}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D(w_i)%3C%5Ctheta_%7B%5Ctext%7Blow%7D%7D)

То есть он слабо связан со всеми темами.

---

## 4.3. Мост

Термин относится к мостам, если:

![n_{\text{high}}(w_i)\geq n_{\text{mult}}](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bhigh%7D%7D(w_i)%5Cgeq%20n_%7B%5Ctext%7Bmult%7D%7D)

В базовом режиме:

![n_{\text{mult}}=2](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bmult%7D%7D%3D2)

То есть термин имеет как минимум две оси, сходство с которыми не ниже ![\theta_{\text{mult}}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmult%7D%7D).

---

## 4.4. Ядро

В исходной методике термин относится к ядру темы ![k_1](https://latex.codecogs.com/svg.latex?k_1), если:

![S_{\max}(w_i)\geq \theta_{\text{high},k_1}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D(w_i)%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck_1%7D)

и

![\delta_i\geq \delta_{12}](https://latex.codecogs.com/svg.latex?%5Cdelta_i%5Cgeq%20%5Cdelta_%7B12%7D)

В исходном описании FMarkup используется строгое условие:

![S_{\max}-S_2>\delta_{12}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D-S_2%3E%5Cdelta_%7B12%7D)

В приложении используется нестрогое сравнение:

![\delta_i\geq \delta_{12}](https://latex.codecogs.com/svg.latex?%5Cdelta_i%5Cgeq%20%5Cdelta_%7B12%7D)

Различие проявляется только на границе равенства.

---

## 4.5. Периферия

В базовой логике периферия определяется интервалом:

![\theta_{\text{med},k_1}\leq S_{\max}(w_i)<\theta_{\text{high},k_1}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmed%7D%2Ck_1%7D%5Cleq%20S_%7B%5Cmax%7D(w_i)%3C%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck_1%7D)

В уточнённой версии приложения периферия также разделяется по доминированию.

---

# 5. Расширенная схема 2×2: уровень × доминирование

В приложении введены два дополнительных класса:

- subCORE — плоское ядро;
- subPERIPH — плоская периферия.

Идея: класс термина определяется двумя независимыми измерениями:

1. **уровень близости** к основной теме;
2. **доминирование** над второй темой.

---

## 5.1. Уровень близости

Вводится уровень:

![L_i=\begin{cases}2, & S_{\max}(w_i)\geq \theta_{\text{high},k_1},\\1, & \theta_{\text{med},k_1}\leq S_{\max}(w_i)<\theta_{\text{high},k_1},\\0, & S_{\max}(w_i)<\theta_{\text{med},k_1}.\end{cases}](https://latex.codecogs.com/svg.latex?L_i%3D%5Cbegin%7Bcases%7D2%2C%20%26%20S_%7B%5Cmax%7D(w_i)%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck_1%7D%2C%5C%5C1%2C%20%26%20%5Ctheta_%7B%5Ctext%7Bmed%7D%2Ck_1%7D%5Cleq%20S_%7B%5Cmax%7D(w_i)%3C%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck_1%7D%2C%5C%5C0%2C%20%26%20S_%7B%5Cmax%7D(w_i)%3C%5Ctheta_%7B%5Ctext%7Bmed%7D%2Ck_1%7D.%5Cend%7Bcases%7D)

---

## 5.2. Доминирование

Вводится индикатор:

![D_i=\mathbf{1}(\delta_i\geq \delta_{12})](https://latex.codecogs.com/svg.latex?D_i%3D%5Cmathbf%7B1%7D(%5Cdelta_i%5Cgeq%20%5Cdelta_%7B12%7D))

Если ![D_i=1](https://latex.codecogs.com/svg.latex?D_i%3D1), термин доминирует над второй темой. Если ![D_i=0](https://latex.codecogs.com/svg.latex?D_i%3D0), термин неоднозначен.

---

## 5.3. Таблица классов 2×2

| Уровень | ![D_i=1](https://latex.codecogs.com/svg.latex?D_i%3D1) | ![D_i=0](https://latex.codecogs.com/svg.latex?D_i%3D0) |
|---|---|---|
| ![L_i=2](https://latex.codecogs.com/svg.latex?L_i%3D2) | CORE | subCORE |
| ![L_i=1](https://latex.codecogs.com/svg.latex?L_i%3D1) | PERIPH | subPERIPH |
| ![L_i=0](https://latex.codecogs.com/svg.latex?L_i%3D0) | UNASSIGNED | UNASSIGNED |

Формально:

![C_{LD}(w_i)=\begin{cases}CORE, & L_i=2,\ D_i=1,\\subCORE, & L_i=2,\ D_i=0,\\PERIPH, & L_i=1,\ D_i=1,\\subPERIPH, & L_i=1,\ D_i=0,\\UNASSIGNED, & L_i=0.\end{cases}](https://latex.codecogs.com/svg.latex?C_%7BLD%7D(w_i)%3D%5Cbegin%7Bcases%7DCORE%2C%20%26%20L_i%3D2%2C%5C%20D_i%3D1%2C%5C%5CsubCORE%2C%20%26%20L_i%3D2%2C%5C%20D_i%3D0%2C%5C%5CPERIPH%2C%20%26%20L_i%3D1%2C%5C%20D_i%3D1%2C%5C%5CsubPERIPH%2C%20%26%20L_i%3D1%2C%5C%20D_i%3D0%2C%5C%5CUNASSIGNED%2C%20%26%20L_i%3D0.%5Cend%7Bcases%7D)

---

## 5.4. Два порядка проверок

Приложение позволяет переключать порядок применения правил.

### Вариант A: MULTI-first

Это порядок, близкий к исходному FMarkup:

![\text{NOISE}\rightarrow\text{MULTI}\rightarrow\text{уровень}\times\text{доминирование}](https://latex.codecogs.com/svg.latex?%5Ctext%7BNOISE%7D%5Crightarrow%5Ctext%7BMULTI%7D%5Crightarrow%5Ctext%7B%D1%83%D1%80%D0%BE%D0%B2%D0%B5%D0%BD%D1%8C%7D%5Ctimes%5Ctext%7B%D0%B4%D0%BE%D0%BC%D0%B8%D0%BD%D0%B8%D1%80%D0%BE%D0%B2%D0%B0%D0%BD%D0%B8%D0%B5%7D)

Формально:

![C_i=\begin{cases}NOISE, & S_{\max}<\theta_{\text{low}},\\MULTI, & n_{\text{high}}\geq n_{\text{mult}},\\C_{LD}, & \text{иначе}.\end{cases}](https://latex.codecogs.com/svg.latex?C_i%3D%5Cbegin%7Bcases%7DNOISE%2C%20%26%20S_%7B%5Cmax%7D%3C%5Ctheta_%7B%5Ctext%7Blow%7D%7D%2C%5C%5CMULTI%2C%20%26%20n_%7B%5Ctext%7Bhigh%7D%7D%5Cgeq%20n_%7B%5Ctext%7Bmult%7D%7D%2C%5C%5CC_%7BLD%7D%2C%20%26%20%5Ctext%7B%D0%B8%D0%BD%D0%B0%D1%87%D0%B5%7D.%5Cend%7Bcases%7D)

### Вариант B: level-first

Сначала проверяется уровень и доминирование:

![C_i=\begin{cases}NOISE, & S_{\max}<\theta_{\text{low}},\\C_{LD}, & L_i>0,\\MULTI, & L_i=0,\ n_{\text{high}}\geq n_{\text{mult}},\\UNASSIGNED, & \text{иначе}.\end{cases}](https://latex.codecogs.com/svg.latex?C_i%3D%5Cbegin%7Bcases%7DNOISE%2C%20%26%20S_%7B%5Cmax%7D%3C%5Ctheta_%7B%5Ctext%7Blow%7D%7D%2C%5C%5CC_%7BLD%7D%2C%20%26%20L_i%3E0%2C%5C%5CMULTI%2C%20%26%20L_i%3D0%2C%5C%20n_%7B%5Ctext%7Bhigh%7D%7D%5Cgeq%20n_%7B%5Ctext%7Bmult%7D%7D%2C%5C%5CUNASSIGNED%2C%20%26%20%5Ctext%7B%D0%B8%D0%BD%D0%B0%D1%87%D0%B5%7D.%5Cend%7Bcases%7D)

Этот порядок позволяет сохранить термины subCORE и subPERIPH, которые в MULTI-first могли быть перехвачены правилом моста.

---

# 6. Достижимость subCORE

Одна из ключевых математических диагностик приложения — проверка достижимости класса subCORE.

## 6.1. Условие subCORE

Термин является кандидатом subCORE, если:

![S_{\max}\geq \theta_{\text{high}}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D)

![\delta=S_{\max}-S_2<\delta_{12}](https://latex.codecogs.com/svg.latex?%5Cdelta%3DS_%7B%5Cmax%7D-S_2%3C%5Cdelta_%7B12%7D)

Отсюда:

![S_2>S_{\max}-\delta_{12}](https://latex.codecogs.com/svg.latex?S_2%3ES_%7B%5Cmax%7D-%5Cdelta_%7B12%7D)

Так как:

![S_{\max}\geq \theta_{\text{high}}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D)

то:

![S_2>\theta_{\text{high}}-\delta_{12}](https://latex.codecogs.com/svg.latex?S_2%3E%5Ctheta_%7B%5Ctext%7Bhigh% permutations%7D-%5Cdelta_%7B12%7D)

*(исправленная ссылка)*:

![S_2>\theta_{\text{high}}-\delta_{12}](https://latex.codecogs.com/svg.latex?S_2%3E%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D-%5Cdelta_%7B12%7D)

---

## 6.2. Почему subCORE может быть пустым

Если:

![\theta_{\text{high}}\geq \theta_{\text{mult}}+\delta_{12}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%2B%5Cdelta_%7B12%7D)

то:

![S_2>\theta_{\text{mult}}](https://latex.codecogs.com/svg.latex?S_2%3E%5Ctheta_%7B%5Ctext%7Bmult%7D%7D)

Следовательно, и первое, и второе сходство превышают порог моста:

![S_{\max}\geq \theta_{\text{mult}},\qquad S_2>\theta_{\text{mult}}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%2C%5Cqquad%20S_2%3E%5Ctheta_%7B%5Ctext%7Bmult%7D%7D)

Значит:

![n_{\text{high}}\geq 2](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bhigh%7D%7D%5Cgeq%202)

При порядке MULTI-first такой термин будет отнесён к MULTI раньше, чем попадёт в subCORE. Следовательно, при условии

![\theta_{\text{high}}\geq \theta_{\text{mult}}+\delta_{12}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%2B%5Cdelta_%7B12%7D)

класс subCORE недостижим.

---

## 6.3. Окно достижимости

Для существования subCORE необходимо:

![\theta_{\text{high}}<\theta_{\text{mult}}+\delta_{12}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D%3C%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%2B%5Cdelta_%7B12%7D)

Ширина окна:

![\Omega_k=\max\left(0,\theta_{\text{mult}}+\delta_{12}-\theta_{\text{high},k}\right)](https://latex.codecogs.com/svg.latex?%5COmega_k%3D%5Cmax%5Cleft(0%2C%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%2B%5Cdelta_%7B12%7D-%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck%7D%5Cright))

Если ![\Omega_k=0](https://latex.codecogs.com/svg.latex?%5COmega_k%3D0), зона subCORE для темы ![k](https://latex.codecogs.com/svg.latex?k) недостижима. Если ![\Omega_k>0](https://latex.codecogs.com/svg.latex?%5COmega_k%3E0), зона достижима.

---

## 6.4. Перехваченные кандидаты

Приложение отдельно считает термины, которые по правилу уровня и доминирования были бы subCORE или subPERIPH, но при порядке MULTI-first получают метку MULTI.

Для subCORE:

![I_{\text{subCORE}}=\#\{i:C_{LD}(w_i)=subCORE,\ n_{\text{high}}\geq n_{\text{mult}}\}](https://latex.codecogs.com/svg.latex?I_%7B%5Ctext%7BsubCORE%7D%7D%3D%5C%23%5C%7Bi%3AC_%7BLD%7D(w_i)%3DsubCORE%2C%5C%20n_%7B%5Ctext%7Bhigh%7D%7D%5Cgeq%20n_%7B%5Ctext%7Bmult%7D%7D%5C%7D)

Для subPERIPH:

![I_{\text{subPERIPH}}=\#\{i:C_{LD}(w_i)=subPERIPH,\ n_{\text{high}}\geq n_{\text{mult}}\}](https://latex.codecogs.com/svg.latex?I_%7B%5Ctext%7BsubPERIPH%7D%7D%3D%5C%23%5C%7Bi%3AC_%7BLD%7D(w_i)%3DsubPERIPH%2C%5C%20n_%7B%5Ctext%7Bhigh%7D%7D%5Cgeq%20n_%7B%5Ctext%7Bmult%7D%7D%5C%7D)

---

# 7. Лаборатория сценариев

Лаборатория рассматривает разметку не как один результат, а как семейство результатов при разных параметрах.

## 7.1. Сценарий

Сценарий — это набор параметров:

![\pi_m=(\theta_{\text{low}},\theta_{\text{mult}},\delta_{12},n_{\text{mult}},\alpha_C,\alpha_P,\text{basis},\text{precedence})](https://latex.codecogs.com/svg.latex?%5Cpi_m%3D(%5Ctheta_%7B%5Ctext%7Blow%7D%7D%2C%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%2C%5Cdelta_%7B12%7D%2Cn_%7B%5Ctext%7Bmult%7D%7D%2C%5Calpha_C%2C%5Calpha_P%2C%5Ctext%7Bbasis%7D%2C%5Ctext%7Bprecedence%7D))

Для каждого сценария ![m](https://latex.codecogs.com/svg.latex?m) и термина ![w_i](https://latex.codecogs.com/svg.latex?w_i) вычисляется класс:

![c_i^{(m)}=f(w_i;\pi_m)](https://latex.codecogs.com/svg.latex?c_i%5E%7B(m)%7D%3Df(w_i%3B%5Cpi_m))

---

## 7.2. Сравнение двух сценариев A и B

Для двух сценариев строится матрица переходов:

![T_{ab}^{A\rightarrow B}=\#\{i:c_i^{(A)}=a,\ c_i^{(B)}=b\}](https://latex.codecogs.com/svg.latex?T_%7Bab%7D%5E%7BA%5Crightarrow%20B%7D%3D%5C%23%5C%7Bi%3Ac_i%5E%7B(A)%7D%3Da%2C%5C%20c_i%5E%7B(B)%7D%3Db%5C%7D)

Диагональ матрицы показывает термины, сохранившие класс. Вне диагонали находятся мигрирующие термины. Число миграций:

![M_{A,B}=\#\{i:c_i^{(A)}\neq c_i^{(B)}\}](https://latex.codecogs.com/svg.latex?M_%7BA%2CB%7D%3D%5C%23%5C%7Bi%3Ac_i%5E%7B(A)%7D%5Cneq%20c_i%5E%7B(B)%7D%5C%7D)

---

## 7.3. Устойчивость термина

Пусть есть ![M](https://latex.codecogs.com/svg.latex?M) сценариев. Для термина ![w_i](https://latex.codecogs.com/svg.latex?w_i) считается частота каждого класса:

![t_i(c)=\#\{m:c_i^{(m)}=c\}](https://latex.codecogs.com/svg.latex?t_i(c)%3D%5C%23%5C%7Bm%3Ac_i%5E%7B(m)%7D%3Dc%5C%7D)

Модальный класс:

![c_i^*=\arg\max_c t_i(c)](https://latex.codecogs.com/svg.latex?c_i%5E*%3D%5Carg%5Cmax_c%20t_i(c))

Устойчивость:

![\rho_i=\frac{\max_c t_i(c)}{M}](https://latex.codecogs.com/svg.latex?%5Crho_i%3D%5Cfrac%7B%5Cmax_c%20t_i(c)%7D%7BM%7D)

Если ![\rho_i=1](https://latex.codecogs.com/svg.latex?%5Crho_i%3D1), термин сохраняет один и тот же класс во всех сценариях. Число различных классов:

![\kappa_i=|\{c:t_i(c)>0\}|](https://latex.codecogs.com/svg.latex?%5Ckappa_i%3D%7C%5C%7Bc%3At_i(c)%3E0%5C%7D%7C)

Термин мигрирует, если ![\kappa_i>1](https://latex.codecogs.com/svg.latex?%5Ckappa_i%3E1).

---

## 7.4. Чувствительность к параметру

Для параметра ![p](https://latex.codecogs.com/svg.latex?p) задаётся диапазон ![p_{\min},p_{\max}](https://latex.codecogs.com/svg.latex?%5Bp_%7B%5Cmin%7D%2Cp_%7B%5Cmax%7D%5D) и число шагов ![L](https://latex.codecogs.com/svg.latex?L). Значения параметра:

![p_j=p_{\min}+\frac{j}{L}(p_{\max}-p_{\min}),\qquad j=0,\ldots,L](https://latex.codecogs.com/svg.latex?p_j%3Dp_%7B%5Cmin%7D%2B%5Cfrac%7Bj%7D%7BL%7D(p_%7B%5Cmax%7D-p_%7B%5Cmin%7D)%2C%5Cqquad%20j%3D0%2C%5Cldots%2CL)

Для каждого ![p_j](https://latex.codecogs.com/svg.latex?p_j) пересчитываются: пороги, классы, численности классов, число недостижимых зон subCORE. Численность класса ![c](https://latex.codecogs.com/svg.latex?c):

![N_c(p_j)=\#\{i:c_i(p_j)=c\}](https://latex.codecogs.com/svg.latex?N_c(p_j)%3D%5C%23%5C%7Bi%3Ac_i(p_j)%3Dc%5C%7D)

Число мёртвых зон:

![D(p_j)=\#\{k:\Omega_k(p_j)=0\}](https://latex.codecogs.com/svg.latex?D(p_j)%3D%5C%23%5C%7Bk%3A%5COmega_k(p_j)%3D0%5C%7D)

---

## 7.5. Границы порогов

Для активного сценария приложение ищет термины, находящиеся около границ решений. При заданном ![\varepsilon](https://latex.codecogs.com/svg.latex?%5Cvarepsilon) термин считается пограничным, если выполняется хотя бы одно условие:

![|S_{\max}-\theta_{\text{high},k_1}|\leq \varepsilon](https://latex.codecogs.com/svg.latex?%7CS_%7B%5Cmax%7D-%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck_1%7D%7C%5Cleq%20%5Cvarepsilon)

![|S_{\max}-\theta_{\text{med},k_1}|\leq \varepsilon](https://latex.codecogs.com/svg.latex?%7CS_%7B%5Cmax%7D-%5Ctheta_%7B%5Ctext%7Bmed%7D%2Ck_1%7D%7C%5Cleq%20%5Cvarepsilon)

![|\delta-\delta_{12}|\leq \varepsilon](https://latex.codecogs.com/svg.latex?%7C%5Cdelta-%5Cdelta_%7B12%7D%7C%5Cleq%20%5Cvarepsilon)

![|S_{\max}-\theta_{\text{mult}}|\leq \varepsilon](https://latex.codecogs.com/svg.latex?%7CS_%7B%5Cmax%7D-%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%7C%5Cleq%20%5Cvarepsilon)

![|S_{\max}-\theta_{\text{low}}|\leq \varepsilon](https://latex.codecogs.com/svg.latex?%7CS_%7B%5Cmax%7D-%5Ctheta_%7B%5Ctext%7Blow%7D%7D%7C%5Cleq%20%5Cvarepsilon)

Эти термины полезны для экспертной проверки, потому что малое изменение порога может изменить их класс.

---

# 8. Математика мостов

## 8.1. Мостность

Мостность термина:

![n_{\text{high}}(w_i)=\sum_{k\in A}\mathbf{1}(s_{ik}\geq \theta_{\text{mult}})](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bhigh%7D%7D(w_i)%3D%5Csum_%7Bk%5Cin%20A%7D%5Cmathbf%7B1%7D(s_%7Bik%7D%5Cgeq%20%5Ctheta_%7B%5Ctext%7Bmult%7D%7D))

Термин считается мостом при:

![n_{\text{high}}\geq n_{\text{mult}}](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bhigh%7D%7D%5Cgeq%20n_%7B%5Ctext%7Bmult%7D%7D)

---

## 8.2. Пара сильнейших осей

Для каждого термина определяется пара двух сильнейших осей:

![(k_1(i),k_2(i))](https://latex.codecogs.com/svg.latex?(k_1(i)%2Ck_2(i)))

Для неориентированной матрицы мостов используется unordered pair:

![p_i=\{\min(k_1,k_2),\max(k_1,k_2)\}](https://latex.codecogs.com/svg.latex?p_i%3D%5C%7B%5Cmin(k_1%2Ck_2)%2C%5Cmax(k_1%2Ck_2)%5C%7D)

Матрица мостов:

![B_{ab}=\#\{i:\text{term is MULTI},\ p_i=\{a,b\}\}](https://latex.codecogs.com/svg.latex?B_%7Bab%7D%3D%5C%23%5C%7Bi%3A%5Ctext%7Bterm%20is%20MULTI%7D%2C%5C%20p_i%3D%5C%7Ba%2Cb%5C%7D%5C%7D)

---

## 8.3. Сортировка сильнейших мостов

Сильные мосты ранжируются по:

1. числу осей выше порога: ![n_{\text{high}}\downarrow](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bhigh%7D%7D%5Cdownarrow);
2. зазору: ![\delta\uparrow](https://latex.codecogs.com/svg.latex?%5Cdelta%5Cuparrow);
3. максимальному сходству: ![S_{\max}\downarrow](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D%5Cdownarrow).

То есть сначала выбираются термины, связанные с большим числом тем, затем — наиболее неоднозначные.

---

## 8.4. Медианный профиль темы

В графиках параллельных координат используется медианный профиль:

![\operatorname{med}_k=\operatorname{median}\{s_{ik}:w_i\in G\}](https://latex.codecogs.com/svg.latex?%5Coperatorname%7Bmed%7D_k%3D%5Coperatorname%7Bmedian%7D%5C%7Bs_%7Bik%7D%3Aw_i%5Cin%20G%5C%7D)

где ![G](https://latex.codecogs.com/svg.latex?G) — выбранная группа терминов, например мосты конкретной темы.

---

# 9. Математика атласа полей

Атлас представляет каждую тему как радиальное поле.

## 9.1. Группа терминов темы

Для темы ![k](https://latex.codecogs.com/svg.latex?k):

![G_k=\{w_i:k_1(i)=k\}](https://latex.codecogs.com/svg.latex?G_k%3D%5C%7Bw_i%3Ak_1(i)%3Dk%5C%7D)

Число терминов:

![n_k=|G_k|](https://latex.codecogs.com/svg.latex?n_k%3D%7CG_k%7C)

Число терминов класса ![c](https://latex.codecogs.com/svg.latex?c):

![n_{k,c}=\#\{w_i\in G_k:C_i=c\}](https://latex.codecogs.com/svg.latex?n_%7Bk%2Cc%7D%3D%5C%23%5C%7Bw_i%5Cin%20G_k%3AC_i%3Dc%5C%7D)

---

## 9.2. Индексы формы поля

### CoreMass

Доля ядра:

![CoreMass_k=\frac{n_{k,CORE}}{n_k}](https://latex.codecogs.com/svg.latex?CoreMass_k%3D%5Cfrac%7Bn_%7Bk%2CCORE%7D%7D%7Bn_k%7D)

Интерпретация: насколько тема опирается на однозначные сильные маркеры.

### FlatCore

Доля плоского ядра внутри всего ядра:

![FlatCore_k=\frac{n_{k,subCORE}}{n_{k,CORE}+n_{k,subCORE}}](https://latex.codecogs.com/svg.latex?FlatCore_k%3D%5Cfrac%7Bn_%7Bk%2CsubCORE%7D%7D%7Bn_%7Bk%2CCORE%7D%2Bn_%7Bk%2CsubCORE%7D%7D)

Если знаменатель равен нулю: ![FlatCore_k=0](https://latex.codecogs.com/svg.latex?FlatCore_k%3D0).

Интерпретация: насколько ядро неоднозначно.

### Specificity

Медианный зазор в ядре и полуядре:

![Specificity_k=\operatorname{median}\{\delta_i:w_i\in G_k,\ C_i\in\{CORE,subCORE\}\}](https://latex.codecogs.com/svg.latex?Specificity_k%3D%5Coperatorname%7Bmedian%7D%5C%7B%5Cdelta_i%3Aw_i%5Cin%20G_k%2C%5C%20C_i%5Cin%5C%7BCORE%2CsubCORE%5C%7D%5C%7D)

Интерпретация: насколько тема отделена от ближайших тем.

### PeriphWidth

Толщина периферии:

![PeriphWidth_k=\max_{w_i\in P_k}S_{\max}(w_i)-\min_{w_i\in P_k}S_{\max}(w_i)](https://latex.codecogs.com/svg.latex?PeriphWidth_k%3D%5Cmax_%7Bw_i%5Cin%20P_k%7DS_%7B%5Cmax%7D(w_i)-%5Cmin_%7Bw_i%5Cin%20P_k%7DS_%7B%5Cmax%7D(w_i))

где

![P_k=\{w_i\in G_k:C_i\in\{PERIPH,subPERIPH\}\}](https://latex.codecogs.com/svg.latex?P_k%3D%5C%7Bw_i%5Cin%20G_k%3AC_i%5Cin%5C%7BPERIPH%2CsubPERIPH%5C%7D%5C%7D)

Если ![P_k=\varnothing](https://latex.codecogs.com/svg.latex?P_k%3D%5Cvarnothing), то ![PeriphWidth_k=0](https://latex.codecogs.com/svg.latex?PeriphWidth_k%3D0).

### Permeability

Проницаемость границы:

![Permeability_k=\frac{n_{k,MULTI}+n_{k,subCORE}+n_{k,subPERIPH}}{n_k}](https://latex.codecogs.com/svg.latex?Permeability_k%3D%5Cfrac%7Bn_%7Bk%2CMULTI%7D%2Bn_%7Bk%2CsubCORE%7D%2Bn_%7Bk%2CsubPERIPH%7D%7D%7Bn_k%7D)

Интерпретация: насколько поле темы открыто другим темам.

### WeakField

Доля слабого поля:

![WeakField_k=\frac{n_{k,NOISE}+n_{k,UNASSIGNED}}{n_k}](https://latex.codecogs.com/svg.latex?WeakField_k%3D%5Cfrac%7Bn_%7Bk%2CNOISE%7D%2Bn_%7Bk%2CUNASSIGNED%7D%7D%7Bn_k%7D)

Интерпретация: насколько тема плохо репрезентирована словарём.

---

## 9.3. Тип поля

Тип темы определяется правилами:

1. если ![WeakField_k\geq 0.50](https://latex.codecogs.com/svg.latex?WeakField_k%5Cgeq%200.50), то тип — слабое поле;
2. иначе если ![Permeability_k\geq 0.45](https://latex.codecogs.com/svg.latex?Permeability_k%5Cgeq%200.45), то тип — мостовое поле;
3. иначе если ![FlatCore_k\geq 0.35](https://latex.codecogs.com/svg.latex?FlatCore_k%5Cgeq%200.35), то тип — плоское ядро;
4. иначе если ![CoreMass_k\geq 0.20\quad\text{и}\quad Specificity_k\geq 0.06](https://latex.codecogs.com/svg.latex?CoreMass_k%5Cgeq%200.20%5Cquad%5Ctext%7B%D0%B8%7D%5Cquad%20Specificity_k%5Cgeq%200.06), то тип — компактное ядро;
5. иначе — диффузное поле.

Порядок правил важен: более специфические состояния проверяются раньше.

---

## 9.4. Радиальная координата точки

В атласе каждый термин отображается точкой. Радиальная величина может выбираться как:

![u_i=1-S_{\max}(w_i)](https://latex.codecogs.com/svg.latex?u_i%3D1-S_%7B%5Cmax%7D(w_i))

или:

![u_i=1-S_2(w_i)](https://latex.codecogs.com/svg.latex?u_i%3D1-S_2(w_i))

или:

![u_i=\delta_i](https://latex.codecogs.com/svg.latex?u_i%3D%5Cdelta_i)

Затем значение нормируется:

![t_i=\frac{u_i-u_{\min}}{u_{\max}-u_{\min}}](https://latex.codecogs.com/svg.latex?t_i%3D%5Cfrac%7Bu_i-u_%7B%5Cmin%7D%7D%7Bu_%7B%5Cmax%7D-u_%7B%5Cmin%7D%7D)

Далее применяется шкала.

### Линейная

![r_i=R t_i](https://latex.codecogs.com/svg.latex?r_i%3DR%20t_i)

### Корневая

![r_i=R\sqrt{t_i}](https://latex.codecogs.com/svg.latex?r_i%3DR%5Csqrt%7Bt_i%7D)

### Логарифмическая

![r_i=R\frac{\log(1+9t_i)}{\log 10}](https://latex.codecogs.com/svg.latex?r_i%3DR%5Cfrac%7B%5Clog(1%2B9t_i)%7D%7B%5Clog%2010%7D)

где ![R](https://latex.codecogs.com/svg.latex?R) — радиус карты.

---

## 9.5. Кольца порогов

Для радиального режима ![u=1-S_{\max}](https://latex.codecogs.com/svg.latex?u%3D1-S_%7B%5Cmax%7D) кольца строятся по значениям:

![u_{\text{high}}=1-\theta_{\text{high},k}](https://latex.codecogs.com/svg.latex?u_%7B%5Ctext%7Bhigh%7D%7D%3D1-%5Ctheta_%7B%5Ctext%7Bhigh%7D%2Ck%7D)

![u_{\text{med}}=1-\theta_{\text{med},k}](https://latex.codecogs.com/svg.latex?u_%7B%5Ctext%7Bmed%7D%7D%3D1-%5Ctheta_%7B%5Ctext%7Bmed%7D%2Ck%7D)

![u_{\text{low}}=1-\theta_{\text{low}}](https://latex.codecogs.com/svg.latex?u_%7B%5Ctext%7Blow%7D%7D%3D1-%5Ctheta_%7B%5Ctext%7Blow%7D%7D)

Их радиусы вычисляются той же функцией нормировки и шкалы.

---

## 9.6. Угловое положение

### По второй оси

![\varphi_i=2\pi\frac{\operatorname{pos}(k_2)}{K}-\frac{\pi}{2}+\epsilon_i](https://latex.codecogs.com/svg.latex?%5Cvarphi_i%3D2%5Cpi%5Cfrac%7B%5Coperatorname%7Bpos%7D(k_2)%7D%7BK%7D-%5Cfrac%7B%5Cpi%7D%7B2%7D%2B%5Cepsilon_i)

где ![\operatorname{pos}(k_2)](https://latex.codecogs.com/svg.latex?%5Coperatorname%7Bpos%7D(k_2)) — позиция второй оси в активном наборе, ![\epsilon_i](https://latex.codecogs.com/svg.latex?%5Cepsilon_i) — детерминированный разброс.

### По классу

![\varphi_i=2\pi\frac{\operatorname{index}(C_i)}{7}-\frac{\pi}{2}+\epsilon_i](https://latex.codecogs.com/svg.latex?%5Cvarphi_i%3D2%5Cpi%5Cfrac%7B%5Coperatorname%7Bindex%7D(C_i)%7D%7B7%7D-%5Cfrac%7B%5Cpi%7D%7B2%7D%2B%5Cepsilon_i)

### По зазору

![\varphi_i=-\frac{\pi}{2}+2\pi\cdot\operatorname{clip}\left(\frac{\delta_i}{0.25},0,1\right)+\epsilon_i](https://latex.codecogs.com/svg.latex?%5Cvarphi_i%3D-%5Cfrac%7B%5Cpi%7D%7B2%7D%2B2%5Cpi%5Ccdot%5Coperatorname%7Bclip%7D%5Cleft(%5Cfrac%7B%5Cdelta_i%7D%7B0.25%7D%2C0%2C1%5Cright)%2B%5Cepsilon_i)

### Равномерный веер

Используется золотой угол:

![\varphi_i=i\cdot 2.3999632297](https://latex.codecogs.com/svg.latex?%5Cvarphi_i%3Di%5Ccdot%202.3999632297)

Это даёт равномерное распределение точек без содержательной угловой семантики.

---

## 9.7. Размер и цвет точки

Базовый размер:

![a_i=a_0](https://latex.codecogs.com/svg.latex?a_i%3Da_0)

Если включён размер по мостности:

![a_i=a_0(0.65+0.26n_{\text{high}})](https://latex.codecogs.com/svg.latex?a_i%3Da_0(0.65%2B0.26n_%7B%5Ctext%7Bhigh%7D%7D))

Цвет может задаваться:

1. функциональным классом;
2. зазором ![\delta](https://latex.codecogs.com/svg.latex?%5Cdelta);
3. мостностью ![n_{\text{high}}](https://latex.codecogs.com/svg.latex?n_%7B%5Ctext%7Bhigh%7D%7D).

Для зазора используется нормировка:

![t=\frac{\delta}{0.2}](https://latex.codecogs.com/svg.latex?t%3D%5Cfrac%7B%5Cdelta%7D%7B0.2%7D)

Для мостности:

![t=\frac{n_{\text{high}}-1}{6}](https://latex.codecogs.com/svg.latex?t%3D%5Cfrac%7Bn_%7B%5Ctext%7Bhigh%7D%7D-1%7D%7B6%7D)

Затем значение ![t](https://latex.codecogs.com/svg.latex?t) отображается на цветовую шкалу viridis или magma.

---

# 10. Сводные графики и статистика

## 10.1. Распределение классов

Для класса ![c](https://latex.codecogs.com/svg.latex?c):

![N_c=\#\{i:C_i=c\}](https://latex.codecogs.com/svg.latex?N_c%3D%5C%23%5C%7Bi%3AC_i%3Dc%5C%7D)

Доля:

![p_c=\frac{N_c}{N}](https://latex.codecogs.com/svg.latex?p_c%3D%5Cfrac%7BN_c%7D%7BN%7D)

В горизонтальных полосах ширина сегмента:

![w_c=100p_c\%](https://latex.codecogs.com/svg.latex?w_c%3D100p_c%5C%25)

---

## 10.2. Распределение по темам

Для темы ![k](https://latex.codecogs.com/svg.latex?k) и класса ![c](https://latex.codecogs.com/svg.latex?c):

![N_{k,c}=\#\{i:k_1(i)=k,\ C_i=c\}](https://latex.codecogs.com/svg.latex?N_%7Bk%2Cc%7D%3D%5C%23%5C%7Bi%3Ak_1(i)%3Dk%2C%5C%20C_i%3Dc%5C%7D)

Общее число терминов темы:

![N_k=\sum_cN_{k,c}](https://latex.codecogs.com/svg.latex?N_k%3D%5Csum_cN_%7Bk%2Cc%7D)

Доля мостов:

![MultiShare_k=\frac{N_{k,MULTI}}{N_k}](https://latex.codecogs.com/svg.latex?MultiShare_k%3D%5Cfrac%7BN_%7Bk%2CMULTI%7D%7D%7BN_k%7D)

---

## 10.3. Логарифмическая шкала

Для графиков с сильной дисбалансировкой классов используется:

![y=\log(1+n)](https://latex.codecogs.com/svg.latex?y%3D%5Clog(1%2Bn))

Это позволяет видеть малые классы рядом с большими.

---

## 10.4. Интервалы максимального сходства

Для каждой темы и класса вычисляется:

![\min S_{\max},\qquad \max S_{\max},\qquad \operatorname{median}S_{\max},\qquad n](https://latex.codecogs.com/svg.latex?%5Cmin%20S_%7B%5Cmax%7D%2C%5Cqquad%20%5Cmax%20S_%7B%5Cmax%7D%2C%5Cqquad%20%5Coperatorname%7Bmedian%7D%20S_%7B%5Cmax%7D%2C%5Cqquad%20n)

Эти значения используются в графике интервалов ![S_{\max}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D).

---

## 10.5. Гистограмма максимального сходства

Диапазон ![0,1](https://latex.codecogs.com/svg.latex?%5B0%2C1%5D) разбивается на интервалы шириной 0.05:

![B_j=[0.05j,0.05(j+1)),\qquad j=0,\ldots,19](https://latex.codecogs.com/svg.latex?B_j%3D%5B0.05j%2C0.05(j%2B1))%2C%5Cqquad%20j%3D0%2C%5Cldots%2C19)

Для каждого интервала считается число терминов:

![h_j=\#\{i:S_{\max}(w_i)\in B_j\}](https://latex.codecogs.com/svg.latex?h_j%3D%5C%23%5C%7Bi%3AS_%7B%5Cmax%7D(w_i)%5Cin%20B_j%5C%7D)

Цвет интервала определяется доминирующим классом внутри интервала.

---

# 11. SQL-представление терминов

В SQL-консоли термин рассматривается как строка таблицы `terms`.

| Поле | Формула |
|---|---|
| `s_max` | ![\max_k s_{ik}](https://latex.codecogs.com/svg.latex?%5Cmax_k%20s_%7Bik%7D) |
| `s2` | второе по величине ![s_{ik}](https://latex.codecogs.com/svg.latex?s_%7Bik%7D) |
| `gap` | ![S_{\max}-S_2](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D-S_2) |
| `dist` | ![1-S_{\max}](https://latex.codecogs.com/svg.latex?1-S_%7B%5Cmax%7D) |
| `dominant` | ![\mathbf{1}(\delta\geq\delta_{12})](https://latex.codecogs.com/svg.latex?%5Cmathbf%7B1%7D(%5Cdelta%5Cgeq%5Cdelta_%7B12%7D)) |
| `n_high` | ![\sum_k\mathbf{1}(s_{ik}\geq\theta_{\text{mult}})](https://latex.codecogs.com/svg.latex?%5Csum_k%5Cmathbf%7B1%7D(s_%7Bik%7D%5Cgeq%5Ctheta_%7B%5Ctext%7Bmult%7D%7D)) |
| `topic_primary` | ![\arg\max_k s_{ik}](https://latex.codecogs.com/svg.latex?%5Carg%5Cmax_k%20s_%7Bik%7D) |
| `category` | результат функциональной разметки |
| `n_topics` | число активных тематических осей |

Агрегаты

![COUNT,\ SUM,\ AVG,\ MIN,\ MAX](https://latex.codecogs.com/svg.latex?COUNT%2C%5C%20SUM%2C%5C%20AVG%2C%5C%20MIN%2C%5C%20MAX)

вычисляются по выбранным группам строк.

---

# 12. Ключевая цепочка расчётов

Расчётная математика приложения строится не на одной формуле классификации, а на цепочке:

![\mathbf{s}_i\rightarrow(S_{\max},S_2,\delta,n_{\text{high}})\rightarrow(\theta_{\text{low}},\theta_{\text{mult}},\theta_{\text{high}},\theta_{\text{med}},\delta_{12})\rightarrow C_i\rightarrow\text{индексы поля и устойчивость}](https://latex.codecogs.com/svg.latex?%5Cmathbf%7Bs%7D_i%5Crightarrow(S_%7B%5Cmax%7D%2CS_2%2C%5Cdelta%2Cn_%7B%5Ctext%7Bhigh%7D%7D)%5Crightarrow(%5Ctheta_%7B%5Ctext%7Blow%7D%7D%2C%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%2C%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D%2C%5Ctheta_%7B%5Ctext%7Bmed%7D%7D%2C%5Cdelta_%7B12%7D)%5Crightarrow%20C_i%5Crightarrow%5Ctext%7B%D0%B8%D0%BD%D0%B4%D0%B5%D0%BA%D1%81%D1%8B%20%D0%BF%D0%BE%D0%BB%D1%8F%20%D0%B8%20%D1%83%D1%81%D1%82%D0%BE%D0%B9%D1%87%D0%B8%D0%B2%D0%BE%D1%81%D1%82%D1%8C%7D)

Ключевые методические элементы:

1. **два сходства вместо одного:** ![S_{\max}](https://latex.codecogs.com/svg.latex?S_%7B%5Cmax%7D) и ![S_2](https://latex.codecogs.com/svg.latex?S_2);
2. **зазор доминирования:** ![\delta=S_{\max}-S_2](https://latex.codecogs.com/svg.latex?%5Cdelta%3DS_%7B%5Cmax%7D-S_2);
3. **мостность:** число осей выше ![\theta_{\text{mult}}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmult%7D%7D);
4. **адаптивные квантильные пороги:** ![\theta_{\text{high}}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D), ![\theta_{\text{med}}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bmed%7D%7D);
5. **порядок проверок:** MULTI-first или level-first;
6. **достижимость subCORE:** ![\theta_{\text{high}}<\theta_{\text{mult}}+\delta_{12}](https://latex.codecogs.com/svg.latex?%5Ctheta_%7B%5Ctext%7Bhigh%7D%7D%3C%5Ctheta_%7B%5Ctext%7Bmult%7D%7D%2B%5Cdelta_%7B12%7D);
7. **сценарная устойчивость:** доля сценариев, в которых термин сохраняет класс;
8. **полевые индексы:** масса ядра, плоскость ядра, проницаемость, толщина периферии, слабое поле.

