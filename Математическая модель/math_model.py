import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
import csv

time_ksp = []
height_ksp = []
horizontal_ksp = []
vertical_speed_ksp = []
horizontal_speed_ksp = []

# Импортирование данных из KSP
with open("ksp_data.csv", "r") as ksp_date:
    reader = csv.reader(ksp_date)
    ksp_date_list = list(reader)
    for i in range(1, len(ksp_date_list)):
        time_ksp.append(float(ksp_date_list[i][0]))
        height_ksp.append(float(ksp_date_list[i][1]))
        horizontal_ksp.append(float(ksp_date_list[i][2]))
        vertical_speed_ksp.append(float(ksp_date_list[i][3]))
        horizontal_speed_ksp.append(float(ksp_date_list[i][4]))

time_array = np.array(time_ksp)
height_array = np.array(height_ksp)
horizontal_array = np.array(horizontal_ksp)
vertical_speed_array = np.array(vertical_speed_ksp)
horizontal_speed_array = np.array(horizontal_speed_ksp)

# Константы
t_1 = 75  # с - момент времени характеризующий отделение двух ТТУ
t_2 = 254  # с - момент времени характеризующий коррекцию угла тангажа до 2 градусов

k_1 = 1431  # кг/с - скорость расхода топлива для одного ТТУ
k_2 = 323  # кг/с - скорость расхода топлива для одного SSME

m_0 = 459416  # кг - стартовая масса ракеты
m_1 = 145489  # кг - масса ракеты без массы двух ТТУ и израсходованного топлива за первый этап полета

U_1 = 2061  # м/с - скорость истечения газов из сопла одного ТТУ
U_2 = 2890  # м/с - скорость истечения газов из сопла одного SSME

factor_thrust = 0.35  # процент работы двигателей SSME на втором этапе
factor_vacuum = 1.08  # коэффициент увеличения тяги двигателей SSME в вакууме

rho_0 = 1.2230948554874  # кг/м³ - плотность воздуха над уровнем моря Кербина
M = 0.02896444  # кг/моль - молярная масса воздуха
g = 9.80665  # м/с² - ускорение свободного падения над уровнем моря Кербина
R_gas = 8.31446262  # Дж/(моль·К) - универсальная газовая постоянная
T = 288.15  # К - температура над уровнем моря

alpha_0 = np.pi / 2  # рад - стартовый угол тангажа ракеты
gamma_1 = 33 * (np.pi / 180) / (t_1 - 5)  # рад/с - коэффициент изменения угла тангажа для первого этапа полета
gamma_2 = 55 * (np.pi / 180) / (162 - t_1)  # рад/с - коэффициент изменения угла тангажа для второго этапа полета

G = 6.67430e-11  # гравитационная постоянная
M_kerbin = 5.2915158e22  # кг - масса Кербина
R = 600000  # м - радиус Кербина

C = 0.4  # коэффициент лобового сопротивления
a_0 = 27  # м2 - площадь поперечного сечения всей ракеты
a_1 = 22  # м2 - площадь поперечного сечения ракеты без двух ТТУ


# Функция вычисления плотности воздуха
def atmospheric_density(h):
    g_h = g * np.power(R, 2) / (np.power(R + h, 2))
    H = (R_gas * T) / (M * g_h)
    rho = rho_0 * np.exp(-h / H)
    return rho

# Функция вычисления линейной интерполяции скорости истечения газов из сопла двигателя от высоты
def linear_interpolation(u, h):
    fraction = 1 + min(1.0, h / 70000)
    fraction_interpolation = min(fraction, factor_vacuum)
    return u * fraction_interpolation

# Решение для первой системы уравнений
def model_first_step(time, state):
    # Распаковка предыдущих состояний
    x1, x2, x3, x4 = state

    # В момент времени t_1 - 5 для корректировки угла тангажа после выключения двух ТТУ, работают только двигатели SSME
    if time < t_1 - 5:
        m = m_0 - time * (2 * k_1 + 3 * k_2)
    else:
        m = m_0 - time * 3 * k_2

    # Вычисление сил в текущий момент времени
    rho = atmospheric_density(x3)
    alpha = alpha_0 - gamma_1 * time
    x5 = np.sqrt(np.power(x2, 2) + np.power(x4, 2))

    # Линейная интерполяция скорости истечения газов из сопла двигателя SSME
    u_ssme = linear_interpolation(U_2, x3)

    # В момент времени t_1 - 5 для корректировки угла тангажа после выключения двух ТТУ, работают только двигатели SSME
    if time < t_1 - 5:
        thrust_force = 2 * U_1 * k_1 + 3 * u_ssme * k_2
    else:
        thrust_force = 3 * u_ssme * k_2

    drag_force = 0.5 * rho * np.power(x5, 2) * C * a_0
    total_forces = thrust_force - drag_force

    x_1_dot = x2
    x_2_dot = (total_forces * np.cos(alpha)) / m
    x_3_dot = x4
    x_4_dot = (total_forces * np.sin(alpha) - (G * M_kerbin * m) / np.power(R + x3, 2)) / m

    return [x_1_dot, x_2_dot, x_3_dot, x_4_dot]

# Решение для второй системы уравнений
def model_second_step(time, state):
    # Распаковка предыдущих состояний
    x1, x2, x3, x4 = state

    # Вычисление сил в текущий момент времени
    m = m_1 - 3 * k_2 * factor_thrust * (time - t_1)
    rho = atmospheric_density(x3)
    alpha = max(alpha_0 - gamma_1 * t_1 - gamma_2 * (time - t_1), 2 * (np.pi / 180))
    x5 = np.sqrt(np.power(x2, 2) + np.power(x4, 2))

    # Линейная интерполяция скорости истечения газов из сопла двигателя SSME
    u_ssme = linear_interpolation(U_2, x3)
    thrust_force = factor_thrust * 3 * u_ssme * k_2

    drag_force = 0.5 * rho * np.power(x5, 2) * C * a_1

    total_forces = thrust_force - drag_force

    x_1_dot = x2 * 0.8
    x_2_dot = (total_forces * np.cos(alpha)) / m
    x_3_dot = x4
    x_4_dot = (total_forces * np.sin(alpha) - (G * M_kerbin * m) / np.power(R + x3, 2)) / m

    return [x_1_dot, x_2_dot, x_3_dot, x_4_dot]


# Начальные условия
interval_t_1 = (0, t_1)  # с - промежуток времени начиная с запуска ракеты заканчивая отделением ТТУ
interval_t_2 = (t_1,
                t_2)  # с - промежуток времени начиная с отделения двух ТТУ заканчивая отделением главного топливного бака

first_state = [0, 0, 0, 0]  # начальные значения для x_1, x_2, x_3, x_4

# Решение для первого этапа
solution_first_step = solve_ivp(model_first_step, interval_t_1, first_state, method='RK45',
                                t_eval=np.linspace(0, t_1, 1000), rtol=1e-9, atol=1e-12)

# Фиксирование последнего состояния
second_state = solution_first_step.y[:, -1]

# Решение для второго этапа относительно последнего состояния
solution_second_step = solve_ivp(model_second_step, interval_t_2, second_state, method='RK45',
                                 t_eval=np.linspace(t_1, t_2, 1000), rtol=1e-9, atol=1e-12)

# Объединение решений
t = np.concatenate([solution_first_step.t, solution_second_step.t])
x_1 = np.concatenate([solution_first_step.y[0], solution_second_step.y[0]])
x_2 = np.concatenate([solution_first_step.y[1], solution_second_step.y[1]])
x_3 = np.concatenate([solution_first_step.y[2], solution_second_step.y[2]])
x_4 = np.concatenate([solution_first_step.y[3], solution_second_step.y[3]])

# Интерполяция модельных данных относительно временных данных из KSP
height_interp = interp1d(t, x_3, kind='linear', fill_value='extrapolate')
horizontal_interp = interp1d(t, x_1, kind='linear', fill_value='extrapolate')
vertical_speed_interp = interp1d(t, x_4, kind='linear', fill_value='extrapolate')
horizontal_speed_interp = interp1d(t, x_2, kind='linear', fill_value='extrapolate')

height = height_interp(time_array)
horizontal = horizontal_interp(time_array)
vertical_speed = vertical_speed_interp(time_array)
horizontal_speed = horizontal_speed_interp(time_array)

# Вычисление погрешности
height_diff = np.abs(height_array - height)
horizontal_diff = np.abs(horizontal_array - horizontal)
vertical_speed_diff = np.abs(vertical_speed_array - vertical_speed)
horizontal_speed_diff = np.abs(horizontal_speed_array - horizontal_speed)

# Построение графиков
fig, axes = plt.subplots(2, 2, figsize=(18, 9))
fig.suptitle('Модель полета шаттла Endeavour (STS-134) с погрешностью', fontsize=14)

# 1). Высота от времени
axes[0, 0].plot(t, x_3, 'b', linewidth=2, label='Высота')
axes[0, 0].plot(time_array, height_array, 'r', linewidth=2, label='Высота в KSP')
axes[0, 0].plot(time_array, height_diff, 'gold', linewidth=2, label='Погрешность')
axes[0, 0].set_xlabel('Время (с)')
axes[0, 0].set_ylabel('Высота (м)')
axes[0, 0].set_title('Высота от времени')
axes[0, 0].legend()

# 2). Скорость по вертикали от времени
axes[0, 1].plot(t, x_4, 'b', linewidth=2, label='Вертикальная скорость')
axes[0, 1].plot(time_array, vertical_speed_array, 'r', linewidth=2, label='Вертикальная скорость в KSP')
axes[0, 1].plot(time_array, np.abs(vertical_speed_diff), 'gold', linewidth=2, label='Погрешность')
axes[0, 1].set_xlabel('Время (с)')
axes[0, 1].set_ylabel('Вертикальная скорость (м/с)')
axes[0, 1].set_title('Скорость по вертикали от времени')
axes[0, 1].legend()

# 3). Смещение по горизонтали от времени
axes[1, 0].plot(t, x_1, 'b', linewidth=2, label='Смещение по горизонтали')
axes[1, 0].plot(time_array, horizontal_array, 'r', linewidth=2, label='Смещение по горизонтали в KSP')
axes[1, 0].plot(time_array, np.abs(horizontal_diff), 'gold', linewidth=2, label='Погрешность')
axes[1, 0].set_xlabel('Время (с)')
axes[1, 0].set_ylabel('Горизонтальное смещение (м)')
axes[1, 0].set_title('Смещение по горизонтали от времени')
axes[1, 0].legend()

# 4). Скорость по горизонтали от времени
axes[1, 1].plot(t, x_2, 'b', linewidth=2, label='Скорость по горизонтали')
axes[1, 1].plot(time_array, horizontal_speed_array, 'r', linewidth=2, label='Скорость по горизонтали в KSP')
axes[1, 1].plot(time_array, np.abs(horizontal_speed_diff), 'gold', linewidth=2, label='Погрешность')
axes[1, 1].set_xlabel('Время (с)')
axes[1, 1].set_ylabel('Горизонтальная скорость (м/с)')
axes[1, 1].set_title('Скорость по горизонтали от времени')
axes[1, 1].legend()

plt.tight_layout()
plt.show()

# Вычисление относительной погрешности в процентах
def calculate_relative_error(ksp_data, model_data):
    epsilon = 1e-6 # Добавление минимального числа для защиты от деления на 0

    relative_error = (np.abs((model_data - ksp_data)) / (ksp_data + epsilon)) * 100
    return relative_error

# Вычисление относительных погрешностей для каждой функции
height_rel_error = calculate_relative_error(height_array, height)
horizontal_rel_error = calculate_relative_error(horizontal_array, horizontal)
vertical_speed_rel_error = calculate_relative_error(vertical_speed_array, vertical_speed)
horizontal_speed_rel_error = calculate_relative_error(horizontal_speed_array, horizontal_speed)

# Построение графика
fig3, ax3 = plt.subplots(figsize=(14, 8))
fig3.suptitle('Относительная погрешность (%)', fontsize=14)

ax3.plot(time_array, height_rel_error, 'r-', linewidth=2, label='Высота')
ax3.plot(time_array, vertical_speed_rel_error, 'b-', linewidth=2, label='Вертикальная скорость')
ax3.plot(time_array, horizontal_rel_error, 'g-', linewidth=2, label='Горизонтальное смещение')
ax3.plot(time_array, horizontal_speed_rel_error, 'purple', linewidth=2, label='Горизонтальная скорость')
ax3.set_xlabel('Время (с)')
ax3.set_ylabel('Относительная погрешность (%)')
ax3.legend()

plt.tight_layout()
plt.show()