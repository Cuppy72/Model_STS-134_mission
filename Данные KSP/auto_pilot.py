import csv
import time
import krpc
from math import radians, sin, cos, sqrt, atan2

t_1 = 75 # c - Момент времени определяющий отделение двух ТТУ
t_2 = 145 # c - Момент времени определяющий коррекцию угла тангажа до 2 градусов

gamma_1 = 33 / t_1 # Коэффициент изменения угла тангажа для первого этапа полета
gamma_2 = 56 / (t_2 - t_1) # Коэффициент изменения угла тангажа для второго этапа

alpha = 90 # Стартовый угол тангажа ракеты

# Создание массивов для данных
time_list = []
height_list = []
horizontal_list = []
vertical_speed_list = []
horizontal_speed_list = []

# Подключение к KSP
conn = krpc.connect(address='192.168.1.20', rpc_port=1337, stream_port=1212)
vessel = conn.space_center.active_vessel

flight_info = vessel.flight(vessel.orbit.body.reference_frame)

# Создание потоков для отслеживания информации о полете
vertical_speed = conn.add_stream(getattr, flight_info, "vertical_speed")
horizontal_speed = conn.add_stream(getattr, flight_info, "horizontal_speed")
height = conn.add_stream(getattr, flight_info, "mean_altitude")

latitude = conn.add_stream(getattr, flight_info, "latitude")
longitude = conn.add_stream(getattr, flight_info, "longitude")

liquid_fuel_info = conn.add_stream(vessel.resources.amount, 'LiquidFuel')
solid_fuel_info = conn.add_stream(vessel.resources.amount, 'SolidFuel')

# Выставление стартовых параметров
vessel.auto_pilot.engage()
vessel.control.throttle = 1
vessel.auto_pilot.target_roll = 0
vessel.auto_pilot.target_pitch_and_heading(alpha, 0)

start_lat = latitude()
start_long = longitude()

# Функция вычисления горизонтального перемещения в данный момент времени
def horizontal_dist(lat, long):
    dlat = radians(lat) - radians(start_lat)
    dlong = radians(long) - radians(start_long)

    a = sin(dlat / 2) ** 2 + cos(radians(start_lat)) * cos(radians(start_long)) * sin(dlong / 2) ** 2
    c = 2 * atan2(sqrt(a), sqrt(1 - a))
    return vessel.orbit.body.equatorial_radius * c

# Фиксирование стартовых состояний
time_list.append(vessel.met)
height_list.append(height())
horizontal_list.append(horizontal_dist(start_lat, start_long))
vertical_speed_list.append(abs(vertical_speed()))
horizontal_speed_list.append(abs(horizontal_speed()))

time.sleep(1)

vessel.control.activate_next_stage()

# Флаги отвечающие за переходы между состояниями
flag_first_step = True
flag_middle_step = False
flag_second_step = False

time_correction_after_ttu = 5

# Основной код автопилота
while True:
    time_now = vessel.met
    time_next = time_now + 1

    # Фиксирование состояний в текущий момент времени
    time_list.append(vessel.met)
    height_list.append(height())
    horizontal_list.append(horizontal_dist(latitude(), longitude()))
    vertical_speed_list.append(abs(vertical_speed()))
    horizontal_speed_list.append(abs(horizontal_speed()))

    # Блок отвечающий за первый этап полета
    if flag_first_step:
        # Изменение угла тангажа до тех пор, пока топливо ТТУ не закончилось
        if solid_fuel_info() > 100:
            alpha -= gamma_1
            vessel.auto_pilot.target_pitch_and_heading(alpha, 0)
        else:
            flag_first_step = False
            flag_middle_step = True

    # Блок отвечающий за промежуточный этап полета
    if flag_middle_step:
        # Корректировка угла тангажа после выключения ТТУ
        if time_correction_after_ttu > 0:
            time_correction_after_ttu -= 1
            vessel.auto_pilot.target_pitch_and_heading(alpha - gamma_1 * 5, 0)
        else:
            # Отделение ТТУ и переход ко второму этапу полета
            flag_middle_step = False
            flag_second_step = True
            vessel.control.activate_next_stage()
            vessel.control.throttle = 0.35

    # Блок отвечающий за второй этап полета
    if flag_second_step:
        # Корректировка угла тангажа до тех пор, пока топливо SSME не закончилось
        if liquid_fuel_info() > 50:
            alpha -= gamma_2
            alpha = max(1, alpha) # Предотвращение изменение угла тангажа меньше чем на 1 градус
            vessel.auto_pilot.target_pitch_and_heading(alpha, 0)
        else:
            # Переход к записи полученных данных
            flag_second_step = False
            vessel.auto_pilot.target_pitch_and_heading(0, 0)
            break

    vessel.auto_pilot.target_roll = 0

    # Блок отвечающий за ожидание
    while vessel.met < time_next:
        pass

# Запись данных в файл
with open('ksp_data.csv', 'w') as ksp_date:
    writer = csv.writer(ksp_date)
    all_date = ["Время", "Высота", "Смещение по горизонтали", "Скорость по вертикали", "Скорость по горизонтали"]

    writer.writerow(all_date)

    for i in range(len(time_list)):
        writer.writerow(
            [time_list[i], height_list[i], horizontal_list[i], vertical_speed_list[i], horizontal_speed_list[i]])
