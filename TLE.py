#!/usr/bin/env python3

from sgp4.api import Satrec, WGS72, jday
from datetime import datetime, timezone, timedelta
import math

WGS84_A = 6378.137
WGS84_F = 1 / 298.257223563
WGS84_E2 = 2 * WGS84_F - WGS84_F ** 2
SPEED_OF_LIGHT = 299792.458

FREQ_HZ = 435e6

NOVOSIBIRSK_TZ = timezone(timedelta(hours=7))


def load_tle_from_file(filename):
    """Читает TLE данные из текстового файла. Поддерживает 2-х и 3-х строчный формат."""
    try:
        with open(filename, 'r', encoding='utf-8') as f:
            # Читаем строки, убираем пробелы/переносы и игнорируем пустые строки
            lines = [line.strip() for line in f if line.strip()]
        
        if len(lines) == 2:
            # Формат: только 2 строки TLE
            return lines[0], lines[1], "Спутник"
        else:
            print("Ошибка: файл должен содержать минимум 2 строки TLE.")
            return None, None, None
    except FileNotFoundError:
        print(f"Ошибка: файл '{filename}' не найден.")
        return None, None, None
    except Exception as e:
        print(f"Ошибка при чтении файла: {e}")
        return None, None, None


def get_observer_location():
    """Запрашивает координаты наблюдателя из терминала с проверкой ввода."""
    while True:
        try:
            lat_str = input("Введите широту наблюдателя (например, 54.6366): ")
            lon_str = input("Введите долготу наблюдателя (например, 83.3045): ")
            alt_str = input("Введите высоту над уровнем моря в км (например, 0.15): ")
            
            lat = float(lat_str)
            lon = float(lon_str)
            alt = float(alt_str)
            
            if not (-90 <= lat <= 90):
                print("Широта должна быть от -90 до 90. Попробуйте снова.\n")
                continue
            if not (-180 <= lon <= 180):
                print("Долгота должна быть от -180 до 180. Попробуйте снова.\n")
                continue
                
            return lat, lon, alt
        except ValueError:
            print("Ошибка: пожалуйста, введите корректные числа.\n")


def datetime_to_jd(dt):
    return (367 * dt.year
            - int(7 * (dt.year + int((dt.month + 9) / 12)) / 4)
            + int(275 * dt.month / 9)
            + dt.day
            + 1721013.5
            + (dt.hour + dt.minute / 60 + dt.second / 3600) / 24)


def calculate_gmst(dt):
    jd = datetime_to_jd(dt)
    gmst_deg = 280.46061837 + 360.98564736629 * (jd - 2451545.0)
    return math.radians(gmst_deg % 360)


def observer_to_eci(lat, lon, alt, dt):
    lat_rad = math.radians(lat)
    lon_rad = math.radians(lon)
    gmst = calculate_gmst(dt)

    r = WGS84_A + alt
    x = r * math.cos(lat_rad) * math.cos(lon_rad + gmst)
    y = r * math.cos(lat_rad) * math.sin(lon_rad + gmst)
    z = r * math.sin(lat_rad)

    return x, y, z


def eci_to_ecef(x, y, z, dt):
    gmst = calculate_gmst(dt)
    cos_g, sin_g = math.cos(gmst), math.sin(gmst)

    x_ecef = x * cos_g + y * sin_g
    y_ecef = -x * sin_g + y * cos_g
    z_ecef = z

    return x_ecef, y_ecef, z_ecef


def ecef_to_geodetic(x, y, z):
    lon = math.degrees(math.atan2(y, x))
    p = math.sqrt(x * x + y * y)

    lat = math.degrees(math.atan2(z, p * (1 - WGS84_E2)))

    for _ in range(5):
        lat_rad = math.radians(lat)
        N = WGS84_A / math.sqrt(1 - WGS84_E2 * math.sin(lat_rad) ** 2)
        h = p / math.cos(lat_rad) - N
        lat = math.degrees(math.atan2(z, p * (1 - WGS84_E2 * N / (N + h))))

    lat_rad = math.radians(lat)
    N = WGS84_A / math.sqrt(1 - WGS84_E2 * math.sin(lat_rad) ** 2)
    h = p / math.cos(lat_rad) - N

    return lat, lon, h


def calculate_visibility(sat_lat, sat_lon, sat_alt, obs_lat, obs_lon, obs_alt):
    lat1, lon1 = math.radians(obs_lat), math.radians(obs_lon)
    lat2, lon2 = math.radians(sat_lat), math.radians(sat_lon)
    dlon = lon2 - lon1

    central_angle = math.acos(
        math.sin(lat1) * math.sin(lat2) +
        math.cos(lat1) * math.cos(lat2) * math.cos(dlon)
    )

    r_obs = WGS84_A + obs_alt
    r_sat = WGS84_A + sat_alt
    range_km = math.sqrt(
        r_obs ** 2 + r_sat ** 2 - 2 * r_obs * r_sat * math.cos(central_angle)
    )

    elevation = math.degrees(math.asin(
        (r_sat * math.cos(central_angle) - r_obs) / range_km
    )) if range_km > 0 else 90.0

    y = math.sin(dlon) * math.cos(lat2)
    x = math.cos(lat1) * math.sin(lat2) - math.sin(lat1) * math.cos(lat2) * math.cos(dlon)
    azimuth = math.degrees(math.atan2(y, x)) % 360

    return azimuth, elevation, range_km


def calculate_doppler(velocity, sat_pos_eci, obs_pos_eci, freq_hz):
    vx, vy, vz = velocity
    sx, sy, sz = sat_pos_eci
    ox, oy, oz = obs_pos_eci

    dx, dy, dz = sx - ox, sy - oy, sz - oz
    range_km = math.sqrt(dx * dx + dy * dy + dz * dz)

    if range_km == 0:
        return 0.0

    radial_vel = (vx * dx + vy * dy + vz * dz) / range_km

    return -freq_hz * radial_vel / SPEED_OF_LIGHT


def find_passes(satellite, start_time, obs_lat, obs_lon, obs_alt, duration_hours=24, min_elevation=10, step_minutes=1):
    passes = []
    current_time = start_time
    end_time = start_time + timedelta(hours=duration_hours)
    step = timedelta(minutes=step_minutes)

    current_pass = None

    while current_time < end_time:
        jd, fr = jday(current_time.year, current_time.month, current_time.day,
                      current_time.hour, current_time.minute, current_time.second)
        error_code, position, velocity = satellite.sgp4(jd, fr)

        if error_code == 0:
            x_ecef, y_ecef, z_ecef = eci_to_ecef(*position, current_time)
            lat, lon, alt = ecef_to_geodetic(x_ecef, y_ecef, z_ecef)

            azimuth, elevation, range_km = calculate_visibility(
                lat, lon, alt, obs_lat, obs_lon, obs_alt
            )

            if elevation > min_elevation:
                if current_pass is None:
                    current_pass = {
                        'aos': current_time,
                        'los': current_time,
                        'max_elevation': elevation,
                        'max_elevation_time': current_time,
                        'max_azimuth': azimuth,
                        'max_range': range_km,
                        'min_range': range_km
                    }
                else:
                    current_pass['los'] = current_time
                    if elevation > current_pass['max_elevation']:
                        current_pass['max_elevation'] = elevation
                        current_pass['max_elevation_time'] = current_time
                        current_pass['max_azimuth'] = azimuth
                    current_pass['min_range'] = min(current_pass['min_range'], range_km)
            else:
                if current_pass is not None:
                    passes.append(current_pass)
                    current_pass = None

        current_time += step

    if current_pass is not None:
        passes.append(current_pass)

    return passes


def main():
    print(" Трекер спутников")
    
    # 1. Запрос имени файла и парсинг TLE
    tle_filename = input("\nВведите путь к TLE файлу: ").strip()
    tle1, tle2, sat_name = load_tle_from_file(tle_filename)
    if not tle1 or not tle2:
        return

    # 2. Запрос геолокации наблюдателя
    print("\n Ввод координат наблюдателя ")
    obs_lat, obs_lon, obs_alt = get_observer_location()

    # 3. Основные вычисления
    local_time = datetime.now(NOVOSIBIRSK_TZ)
    dt = local_time.astimezone(timezone.utc)

    satellite = Satrec.twoline2rv(tle1, tle2, WGS72)

    jd, fr = jday(dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second)
    error_code, position, velocity = satellite.sgp4(jd, fr)

    if error_code != 0:
        print(f"ОШИБКА SGP4: код {error_code}")
        return

    obs_pos_eci = observer_to_eci(obs_lat, obs_lon, obs_alt, dt)

    x_ecef, y_ecef, z_ecef = eci_to_ecef(*position, dt)
    lat, lon, alt = ecef_to_geodetic(x_ecef, y_ecef, z_ecef)

    azimuth, elevation, range_km = calculate_visibility(
        lat, lon, alt, obs_lat, obs_lon, obs_alt
    )

    doppler = calculate_doppler(velocity, position, obs_pos_eci, FREQ_HZ)

    speed = math.sqrt(sum(v ** 2 for v in velocity))
    
    # Извлечение NORAD ID из первой строки TLE (символы с 3 по 7)
    norad_id = tle1[2:7].strip() if len(tle1) > 7 else "N/A"

    print("\n" + " " * 10)
    print(f"{sat_name.upper()} (NORAD: {norad_id})")
    print(" " * 10)
    print(f"МЕСТНОЕ ВРЕМЯ:    {local_time.strftime('%H:%M:%S')}")
    print(f"UTC:              {dt.strftime('%H:%M:%S')}")
    print(f"ШИРОТА:           {lat:.2f}")
    print(f"ДОЛГОТА:          {lon:.2f}")
    print(f"ВЫСОТА [км]:      {alt:.2f}")
    print(f"СКОРОСТЬ [км/c]:  {speed:.2f}")
    print(f"АЗИМУТ:           {azimuth:.1f}")
    print(f"УГОЛ МЕСТА:       {elevation:.2f}")
    print(f"ДАЛЬНОСТЬ [км]:   {range_km:.2f}")
    print(f"ВИДИМОСТЬ:        {'ВИДИМ' if elevation > 0 else 'НЕ ВИДИМ'}")
    print(f"ДОПЛЕР [кГц]:     {doppler / 1000:.3f}")
    print(f"ЧАСТОТА [МГц]:    {(FREQ_HZ + doppler) / 1e6:.6f}")

    print("\nПРОЛЁТЫ ЗА СЛЕДУЮЩИЕ 24 ЧАСА (угол > 10°):")
    print(" ")
    passes = find_passes(satellite, local_time, obs_lat, obs_lon, obs_alt, duration_hours=24, min_elevation=10)

    if passes:
        for i, p in enumerate(passes, 1):
            duration = (p['los'] - p['aos']).seconds // 60
            print(f"Пролёт #{i}:")
            print(f"  AOS (вход):     {p['aos'].strftime('%H:%M:%S')} | Азимут: {p['max_azimuth']:.0f}°")
            print(f"  TCA (максимум): {p['max_elevation_time'].strftime('%H:%M:%S')} | Угол: {p['max_elevation']:.1f}°")
            print(f"  LOS (выход):    {p['los'].strftime('%H:%M:%S')}")
            print(f"  Длительность:   {duration} мин")
            print(f"  Мин. дальность: {p['min_range']:.0f} км")
            print()
    else:
        print("Пролётов не найдено")


if __name__ == "__main__":
    main()