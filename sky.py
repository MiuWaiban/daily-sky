#!/usr/bin/env python3
"""每日月相与五大行星可见性卡。

天象位置采用 JPL 近似轨道根数和低精度太阳位置算法，升落时刻约 ±10 分钟。
观测参考点为东八区通用参考点（35°N, 120°E），不对应具体城市。
"""

from __future__ import annotations

import math
import os
import random
import re
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

CST = timezone(timedelta(hours=8), name="CST")
REFERENCE_LAT = 35.0
REFERENCE_LON = 120.0
SYNODIC_MONTH = 29.530588853
KNOWN_NEW_MOON = datetime(2000, 1, 6, 18, 14, tzinfo=timezone.utc)

# JPL approximate Keplerian elements and rates, referred to J2000.
# a (AU), e, I (deg), L (deg), longitude of perihelion (deg), longitude of node (deg)
ELEMENTS = {
    "Mercury": (
        (0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593),
        (0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081),
    ),
    "Venus": (
        (0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255),
        (0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418),
    ),
    "Earth": (
        (0.99900261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0),
        (0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0),
    ),
    "Mars": (
        (1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891),
        (0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343),
    ),
    "Jupiter": (
        (5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909),
        (-0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106),
    ),
    "Saturn": (
        (9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448),
        (-0.00025060, -0.00050991, 0.00193609, 1222.49362201, -0.41897216, -0.28867794),
    ),
}

PLANETS = [
    ("Mercury", "水星"),
    ("Venus", "金星"),
    ("Mars", "火星"),
    ("Jupiter", "木星"),
    ("Saturn", "土星"),
]


def norm_degrees(value: float) -> float:
    return value % 360.0


def julian_day(dt: datetime) -> float:
    return dt.timestamp() / 86400.0 + 2440587.5


def centuries_past_j2000(dt: datetime) -> float:
    return (julian_day(dt) - 2451545.0) / 36525.0


def solve_kepler(mean_anomaly_deg: float, eccentricity: float) -> float:
    """Return eccentric anomaly in degrees."""
    m = math.radians(norm_degrees(mean_anomaly_deg))
    # A robust starting value for Mercury's comparatively large eccentricity.
    e_anom = m + eccentricity * math.sin(m) * (1.0 + eccentricity * math.cos(m))
    for _ in range(30):
        delta = (e_anom - eccentricity * math.sin(e_anom) - m) / (
            1.0 - eccentricity * math.cos(e_anom)
        )
        e_anom -= delta
        if abs(delta) < 1e-10:
            break
    return math.degrees(e_anom)


def heliocentric_ecliptic(name: str, dt: datetime) -> tuple[float, float, float]:
    """Return heliocentric ecliptic rectangular coordinates in AU."""
    base, rates = ELEMENTS[name]
    t = centuries_past_j2000(dt)
    a, e, inc, mean_lon, peri_lon, node_lon = (
        base[i] + rates[i] * t for i in range(6)
    )
    argument_peri = peri_lon - node_lon
    mean_anomaly = mean_lon - peri_lon
    e_anom = math.radians(solve_kepler(mean_anomaly, e))

    x_orb = a * (math.cos(e_anom) - e)
    y_orb = a * math.sqrt(1.0 - e * e) * math.sin(e_anom)

    w = math.radians(argument_peri)
    inc_r = math.radians(inc)
    node = math.radians(node_lon)
    cos_w, sin_w = math.cos(w), math.sin(w)
    cos_i, sin_i = math.cos(inc_r), math.sin(inc_r)
    cos_n, sin_n = math.cos(node), math.sin(node)

    x = (cos_w * cos_n - sin_w * sin_n * cos_i) * x_orb + (
        -sin_w * cos_n - cos_w * sin_n * cos_i
    ) * y_orb
    y = (cos_w * sin_n + sin_w * cos_n * cos_i) * x_orb + (
        -sin_w * sin_n + cos_w * cos_n * cos_i
    ) * y_orb
    z = (sin_w * sin_i) * x_orb + (cos_w * sin_i) * y_orb
    return x, y, z


def ecliptic_to_equatorial(lon_deg: float, lat_deg: float, dt: datetime) -> tuple[float, float]:
    """Convert ecliptic longitude/latitude to RA/Dec in degrees."""
    t = centuries_past_j2000(dt)
    obliquity = math.radians(23.43929111 - 0.01300417 * t)
    lon = math.radians(lon_deg)
    lat = math.radians(lat_deg)
    x = math.cos(lat) * math.cos(lon)
    y = math.cos(lat) * math.sin(lon)
    z = math.sin(lat)
    y_eq = y * math.cos(obliquity) - z * math.sin(obliquity)
    z_eq = y * math.sin(obliquity) + z * math.cos(obliquity)
    ra = norm_degrees(math.degrees(math.atan2(y_eq, x)))
    dec = math.degrees(math.asin(z_eq))
    return ra, dec


def planet_radec(name: str, dt: datetime) -> tuple[float, float, float, float]:
    px, py, pz = heliocentric_ecliptic(name, dt)
    ex, ey, ez = heliocentric_ecliptic("Earth", dt)
    gx, gy, gz = px - ex, py - ey, pz - ez
    distance = math.sqrt(gx * gx + gy * gy + gz * gz)
    lon = norm_degrees(math.degrees(math.atan2(gy, gx)))
    lat = math.degrees(math.asin(gz / distance))
    ra, dec = ecliptic_to_equatorial(lon, lat, dt)
    return ra, dec, lon, lat


def sun_radec(dt: datetime) -> tuple[float, float]:
    ex, ey, ez = heliocentric_ecliptic("Earth", dt)
    distance = math.sqrt(ex * ex + ey * ey + ez * ez)
    lon = norm_degrees(math.degrees(math.atan2(-ey, -ex)))
    lat = math.degrees(math.asin(-ez / distance))
    return ecliptic_to_equatorial(lon, lat, dt)


def gmst_degrees(dt: datetime) -> float:
    jd = julian_day(dt)
    t = (jd - 2451545.0) / 36525.0
    return norm_degrees(
        280.46061837
        + 360.98564736629 * (jd - 2451545.0)
        + 0.000387933 * t * t
        - t * t * t / 38710000.0
    )


def altitude_degrees(ra: float, dec: float, dt: datetime) -> float:
    lst = norm_degrees(gmst_degrees(dt) + REFERENCE_LON)
    hour_angle = math.radians(((lst - ra + 180.0) % 360.0) - 180.0)
    lat = math.radians(REFERENCE_LAT)
    dec_r = math.radians(dec)
    sin_alt = math.sin(dec_r) * math.sin(lat) + math.cos(dec_r) * math.cos(lat) * math.cos(hour_angle)
    return math.degrees(math.asin(max(-1.0, min(1.0, sin_alt))))


def angular_separation(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_sep = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_sep))))


def interpolate_crossing(
    t0: datetime, alt0: float, t1: datetime, alt1: float
) -> datetime:
    if alt1 == alt0:
        return t1
    fraction = -alt0 / (alt1 - alt0)
    return t0 + (t1 - t0) * fraction


def altitude_samples(kind: str, start: datetime, end: datetime) -> list[tuple[datetime, float, float, float]]:
    samples: list[tuple[datetime, float, float, float]] = []
    current = start
    while current <= end:
        utc = current.astimezone(timezone.utc)
        if kind == "Sun":
            ra, dec = sun_radec(utc)
        else:
            ra, dec, _, _ = planet_radec(kind, utc)
        alt = altitude_degrees(ra, dec, utc)
        samples.append((current, alt, ra, dec))
        current += timedelta(minutes=2)
    return samples


def find_sunset(day: date) -> datetime | None:
    start = datetime(day.year, day.month, day.day, 12, tzinfo=CST)
    samples = altitude_samples("Sun", start, start + timedelta(hours=12))
    for (t0, a0, _, _), (t1, a1, _, _) in zip(samples, samples[1:]):
        if a0 >= 0.0 > a1:
            return interpolate_crossing(t0, a0, t1, a1)
    return None


def daily_events(kind: str, day: date) -> dict:
    """Calculate the rise/transit/set cycle whose transit falls on the given date."""
    day_start = datetime(day.year, day.month, day.day, tzinfo=CST)
    day_end = day_start + timedelta(days=1)
    # Search a wider window so rise/set can be paired with the transit on `day`
    # even when they fall shortly before or after local midnight.
    samples = altitude_samples(kind, day_start - timedelta(hours=18), day_end + timedelta(hours=18))

    transit_candidates = [item for item in samples if day_start <= item[0] < day_end]
    transit_time, transit_alt, _, _ = max(transit_candidates, key=lambda item: item[1])

    rise = None
    setting = None
    for (t0, a0, _, _), (t1, a1, _, _) in zip(samples, samples[1:]):
        if a0 < 0.0 <= a1:
            crossing = interpolate_crossing(t0, a0, t1, a1)
            if crossing <= transit_time:
                rise = crossing
        if a0 >= 0.0 > a1:
            crossing = interpolate_crossing(t0, a0, t1, a1)
            if crossing >= transit_time and setting is None:
                setting = crossing

    sunset = find_sunset(day)
    evening_max = -90.0
    evening_best_time = None
    separation_at_sunset = None
    if kind != "Sun" and sunset is not None:
        evening_samples = [item for item in samples if sunset <= item[0] <= day_end]
        if evening_samples:
            evening_best_time, evening_max, pra, pdec = max(evening_samples, key=lambda item: item[1])
            sra, sdec = sun_radec(sunset.astimezone(timezone.utc))
            separation_at_sunset = angular_separation(pra, pdec, sra, sdec)

    return {
        "rise": rise,
        "transit": transit_time,
        "transit_alt": transit_alt,
        "set": setting,
        "sunset": sunset,
        "evening_max": evening_max,
        "evening_best_time": evening_best_time,
        "separation": separation_at_sunset,
    }


def format_time(value: datetime | None) -> str:
    return value.strftime("%H:%M") if value is not None else "—"


def format_event_time(value: datetime | None, day: date) -> str:
    if value is None:
        return "—"
    label = value.strftime("%H:%M")
    if value.date() < day:
        return f"前日 {label}"
    if value.date() > day:
        return f"次日 {label}"
    return label


def moon_phase(dt: datetime) -> tuple[float, float, str]:
    age = ((dt.astimezone(timezone.utc) - KNOWN_NEW_MOON).total_seconds() / 86400.0) % SYNODIC_MONTH
    fraction = age / SYNODIC_MONTH
    illumination = (1.0 - math.cos(2.0 * math.pi * fraction)) / 2.0
    if fraction < 0.0254 or fraction >= 0.9746:
        name = "新月"
    elif fraction < 0.2246:
        name = "娥眉月"
    elif fraction < 0.2754:
        name = "上弦月"
    elif fraction < 0.4746:
        name = "盈凸月"
    elif fraction < 0.5254:
        name = "满月"
    elif fraction < 0.7246:
        name = "亏凸月"
    elif fraction < 0.7754:
        name = "下弦月"
    else:
        name = "残月"
    return age, illumination, name


def load_font(size: int, bold: bool = False) -> ImageFont.ImageFont:
    candidates = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
    ]
    for path in candidates:
        if os.path.exists(path):
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def draw_moon(day: date, age: float, illumination: float, phase_name: str, output: Path) -> None:
    width, height = 1200, 800
    image = Image.new("RGB", (width, height), (5, 9, 24))
    draw = ImageDraw.Draw(image, "RGBA")

    # Deterministic stars.
    rng = random.Random(day.isoformat())
    for _ in range(260):
        x = rng.randrange(width)
        y = rng.randrange(height)
        r = rng.choice((1, 1, 1, 2))
        alpha = rng.randrange(70, 230)
        draw.ellipse((x - r, y - r, x + r, y + r), fill=(220, 232, 255, alpha))

    cx, cy, radius = width // 2, 355, 245
    fraction = age / SYNODIC_MONTH
    theta = 2.0 * math.pi * fraction
    terminator_cos = math.cos(theta)

    # Soft glow and dark lunar disk.
    for glow_r, alpha in ((285, 18), (268, 28), (256, 42)):
        draw.ellipse(
            (cx - glow_r, cy - glow_r, cx + glow_r, cy + glow_r),
            fill=(190, 205, 225, alpha),
        )
    draw.ellipse(
        (cx - radius, cy - radius, cx + radius, cy + radius),
        fill=(31, 38, 54),
        outline=(112, 126, 150),
        width=2,
    )

    # Pixel-level illuminated limb/terminator. In the northern hemisphere,
    # the right side is lit while waxing and the left side while waning.
    pixels = image.load()
    bright = (238, 240, 226)
    for y in range(cy - radius, cy + radius + 1):
        dy = y - cy
        half_width = math.sqrt(max(0.0, radius * radius - dy * dy))
        boundary = terminator_cos * half_width
        for x in range(cx - radius, cx + radius + 1):
            dx = x - cx
            if dx * dx + dy * dy > radius * radius:
                continue
            lit = dx >= boundary if fraction <= 0.5 else dx <= boundary
            if lit:
                # Slight radial shading keeps the disk from looking flat.
                shade = 1.0 - 0.18 * (math.sqrt(dx * dx + dy * dy) / radius)
                pixels[x, y] = tuple(int(channel * shade) for channel in bright)

    # A few subtle craters, clipped naturally to the bright side by checking geometry.
    craters = [(-88, -62, 34), (64, -96, 26), (-28, 42, 44), (104, 72, 30), (-116, 92, 22), (30, 128, 24)]
    for dx, dy, cr in craters:
        half_width = math.sqrt(max(0.0, radius * radius - dy * dy))
        boundary = terminator_cos * half_width
        lit = dx >= boundary if fraction <= 0.5 else dx <= boundary
        if lit and abs(dx - boundary) > cr:
            draw.ellipse(
                (cx + dx - cr, cy + dy - cr, cx + dx + cr, cy + dy + cr),
                fill=(205, 207, 194, 58),
                outline=(170, 174, 163, 70),
                width=2,
            )

    title_font = load_font(42, bold=True)
    text_font = load_font(27)
    small_font = load_font(22)
    draw.text((60, 48), "Daily Moon", font=title_font, fill=(240, 245, 255))
    draw.text((60, 105), day.isoformat(), font=text_font, fill=(174, 190, 216))
    draw.text(
        (60, 690),
        f"Illumination {illumination * 100:.1f}%  |  Age {age:.1f} d",
        font=text_font,
        fill=(232, 238, 250),
    )
    draw.text(
        (60, 730),
        "35N, 120E reference  |  approximate",
        font=small_font,
        fill=(155, 171, 198),
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    image.save(output, format="PNG", optimize=True)


def visibility_text(events: dict) -> tuple[str, str]:
    evening_max = events["evening_max"]
    separation = events["separation"]
    if separation is not None and separation < 12.0:
        return "难见", f"与太阳角距约 {separation:.0f}°"
    if evening_max >= 20.0:
        return "可见", f"晚间最高约 {evening_max:.0f}°"
    if evening_max > 0.0:
        return "低空可见", f"晚间最高约 {evening_max:.0f}°"
    return "不可见", "日落后至午夜在地平线下"


def build_daily_page(day: date, age: float, illumination: float, phase_name: str) -> str:
    sun_events = daily_events("Sun", day)
    rows = []
    for english, chinese in PLANETS:
        events = daily_events(english, day)
        visibility, note = visibility_text(events)
        rows.append(
            "| {name} | {rise} | {transit} | {set_} | {alt:.0f}° | {vis} | {note} |".format(
                name=chinese,
                rise=format_event_time(events["rise"], day),
                transit=format_event_time(events["transit"], day),
                set_=format_event_time(events["set"], day),
                alt=events["transit_alt"],
                vis=visibility,
                note=note,
            )
        )

    return f"""# 每日天象 · {day.isoformat()}

![今日月相](../../../moon/{day.isoformat()}.png)

## 月相

- 月相：**{phase_name}**
- 月龄：{age:.1f} 天
- 照亮比例：{illumination * 100:.1f}%
- 参考点日落：{format_time(sun_events['sunset'])}（北京时间）

## 五大行星

| 行星 | 升起 | 中天 | 落下 | 中天高度 | 日落后至午夜 | 备注 |
| --- | --- | --- | --- | ---: | --- | --- |
{chr(10).join(rows)}

> 观测参考点为东八区通用参考点（35°N, 120°E），不对应具体城市。行星位置采用 JPL 近似轨道根数，升起、中天和落下时刻约 ±10 分钟；未计大气折射、云层和地平线遮挡。
"""


def update_readme(day: date, age: float, illumination: float, phase_name: str) -> None:
    readme_path = Path("README.md")
    readme = readme_path.read_text(encoding="utf-8")
    daily_rel = f"daily/{day:%Y}/{day:%m}/{day.isoformat()}.md"
    today_block = f"""<!-- TODAY -->
## 今日天象 · {day.isoformat()}

![今日月相](moon/{day.isoformat()}.png)

**{phase_name}** · 月龄 {age:.1f} 天 · 照亮比例 {illumination * 100:.1f}%

[查看今日五大行星升落表]({daily_rel})
<!-- /TODAY -->"""
    readme = re.sub(r"<!-- TODAY -->.*?<!-- /TODAY -->", today_block, readme, flags=re.S)

    archive_files = sorted(Path("daily").glob("*/*/*.md"), reverse=True)
    archive_lines = []
    current_month = None
    for path in archive_files:
        month = f"{path.parts[1]}-{path.parts[2]}"
        if month != current_month:
            archive_lines.append(f"\n### {month}\n")
            current_month = month
        archive_lines.append(f"- [{path.stem}]({path.as_posix()})")
    archive_block = "<!-- ARCHIVE -->" + "\n".join(archive_lines) + "\n<!-- /ARCHIVE -->"
    readme = re.sub(r"<!-- ARCHIVE -->.*?<!-- /ARCHIVE -->", archive_block, readme, flags=re.S)
    readme_path.write_text(readme, encoding="utf-8")


def main() -> None:
    now = datetime.now(CST)
    day = now.date()
    age, illumination, phase_name = moon_phase(now)

    moon_path = Path("moon") / f"{day.isoformat()}.png"
    draw_moon(day, age, illumination, phase_name, moon_path)

    page = build_daily_page(day, age, illumination, phase_name)
    daily_path = Path("daily") / f"{day:%Y}" / f"{day:%m}" / f"{day.isoformat()}.md"
    daily_path.parent.mkdir(parents=True, exist_ok=True)
    daily_path.write_text(page, encoding="utf-8")

    update_readme(day, age, illumination, phase_name)
    print(f"{day}: {phase_name}, illumination {illumination * 100:.1f}%, age {age:.1f} d")


if __name__ == "__main__":
    main()
