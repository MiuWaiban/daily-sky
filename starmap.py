#!/usr/bin/env python3
"""当晚星图：计算今晚 22:00（东八区，通用参考点 35°N, 120°E）的可见星空并渲染圆形星图。

星表数据：stars.json（源自 d3-celestial 的 Yale Bright Star Catalog / Hipparcos 派生数据，
筛选星等 ≤ 4.2 的亮星 632 颗与 88 个星座连线）。恒星时与地平坐标用标准公式计算，
月亮位置用低精度公式估算，时刻与位置误差约数分钟量级，仅供观星参考。
"""
import json, math, os
from datetime import datetime, timedelta, timezone

from PIL import Image, ImageDraw, ImageFont

CST = timezone(timedelta(hours=8))
LAT, LON = 35.0, 120.0  # 东八区通用参考点

NAMES = {
    "And": "仙女座", "Aql": "天鹰座", "Ari": "白羊座", "Aur": "御夫座", "Boo": "牧夫座",
    "Cas": "仙后座", "Cep": "仙王座", "Cet": "鲸鱼座", "CMa": "大犬座", "CMi": "小犬座",
    "Cnc": "巨蟹座", "Cyg": "天鹅座", "Dra": "天龙座", "Gem": "双子座", "Her": "武仙座",
    "Leo": "狮子座", "Lib": "天秤座", "Lyr": "天琴座", "Oph": "蛇夫座", "Ori": "猎户座",
    "Peg": "飞马座", "Per": "英仙座", "Psc": "双鱼座", "Sco": "天蝎座", "Sgr": "人马座",
    "Tau": "金牛座", "UMa": "大熊座", "UMi": "小熊座", "Vir": "室女座", "Aqr": "宝瓶座",
    "Cap": "摩羯座", "Crv": "乌鸦座", "Hya": "长蛇座", "Lep": "天兔座", "Ser": "巨蛇座",
    "Tri": "三角座", "Vul": "狐狸座", "Del": "海豚座", "Equ": "小马座", "Sge": "天箭座",
    "CrB": "北冕座", "CVn": "猎犬座", "Com": "后发座", "Lyn": "天猫座", "Mon": "麒麟座",
    "Pup": "船尾座", "Pyx": "罗盘座", "Sct": "盾牌座", "Sex": "六分仪座", "Vel": "船帆座",
}

def gmst_deg(dt_utc):
    jd = dt_utc.timestamp() / 86400.0 + 2440587.5
    t = (jd - 2451545.0) / 36525.0
    g = 280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * t * t
    return g % 360.0

def altaz(ra_deg, dec_deg, lst_deg):
    lat = math.radians(LAT)
    dec = math.radians(dec_deg)
    ha = math.radians((lst_deg - ra_deg) % 360.0)
    alt = math.asin(math.sin(dec) * math.sin(lat) + math.cos(dec) * math.cos(lat) * math.cos(ha))
    az = math.atan2(-math.cos(dec) * math.sin(ha),
                    math.sin(dec) * math.cos(lat) - math.cos(dec) * math.sin(lat) * math.cos(ha))
    return math.degrees(alt), math.degrees(az) % 360.0

def moon_radec(dt_utc):
    """低精度月亮地心赤经赤纬（误差约 0.3°）。"""
    d = dt_utc.timestamp() / 86400.0 - 10957.5  # days since J2000 approx
    L = (218.316 + 13.176396 * d) % 360.0
    M = math.radians((134.963 + 13.064993 * d) % 360.0)
    F = math.radians((93.272 + 13.229350 * d) % 360.0)
    lon = L + 6.289 * math.sin(M)
    lat = 5.128 * math.sin(F)
    eps = math.radians(23.439)
    lam, bet = math.radians(lon), math.radians(lat)
    ra = math.degrees(math.atan2(math.sin(lam) * math.cos(eps) - math.tan(bet) * math.sin(eps), math.cos(lam))) % 360.0
    dec = math.degrees(math.asin(math.sin(bet) * math.cos(eps) + math.cos(bet) * math.sin(eps) * math.sin(lam)))
    return ra, dec

def load_font(size):
    for p in ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
              "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
              "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"):
        if os.path.exists(p):
            try:
                return ImageFont.truetype(p, size)
            except Exception:
                pass
    return ImageFont.load_default()

def main():
    data = json.load(open("stars.json", encoding="utf-8"))
    now_cst = datetime.now(CST)
    day = now_cst.date()
    tonight = datetime(day.year, day.month, day.day, 22, 0, tzinfo=CST)
    lst = (gmst_deg(tonight.astimezone(timezone.utc)) + LON) % 360.0

    S = 1200
    img = Image.new("RGB", (S, S), (5, 8, 22))
    d = ImageDraw.Draw(img)
    cx = cy = S // 2
    R = 540
    # 背景圆与高度圈
    d.ellipse([cx - R, cy - R, cx + R, cy + R], fill=(8, 12, 32), outline=(70, 90, 140), width=2)
    for alt in (30, 60):
        r = R * (90 - alt) / 90.0
        d.ellipse([cx - r, cy - r, cx + r, cy + r], outline=(35, 48, 80), width=1)
    d.text((cx - 6, cy - R - 34), "N", font=load_font(26), fill=(200, 215, 240))
    d.text((cx - 6, cy + R + 8), "S", font=load_font(26), fill=(200, 215, 240))
    d.text((cx - R - 30, cy - 12), "E", font=load_font(26), fill=(200, 215, 240))
    d.text((cx + R + 10, cy - 12), "W", font=load_font(26), fill=(200, 215, 240))

    def xy(alt, az):
        r = R * (90.0 - alt) / 90.0
        a = math.radians(az)
        return cx - r * math.sin(a), cy - r * math.cos(a)

    visible_const = []
    # 星座连线
    for abbr, segs in data["lines"].items():
        pts_all = []
        for seg in segs:
            pts = []
            for ra, dec in seg:
                alt, az = altaz(ra, dec, lst)
                pts.append((alt, az))
            for (a1, z1), (a2, z2) in zip(pts, pts[1:]):
                if a1 > 0 and a2 > 0:
                    d.line([xy(a1, z1), xy(a2, z2)], fill=(60, 85, 140), width=1)
            pts_all += [p for p in pts if p[0] > 5]
        if len(pts_all) >= 3 and abbr in NAMES:
            visible_const.append(abbr)
    # 恒星
    vis_stars = 0
    for ra, dec, mag in data["stars"]:
        alt, az = altaz(ra, dec, lst)
        if alt <= 0:
            continue
        vis_stars += 1
        x, y = xy(alt, az)
        r = max(1.2, 4.6 - 0.85 * mag)
        bright = int(255 - max(0.0, mag) * 28)
        col = (bright, bright, min(255, bright + 15))
        d.ellipse([x - r, y - r, x + r, y + r], fill=col)
    # 月亮
    mra, mdec = moon_radec(tonight.astimezone(timezone.utc))
    malt, maz = altaz(mra, mdec, lst)
    moon_note = "月亮今晚不在地平线以上"
    if malt > 0:
        x, y = xy(malt, maz)
        d.ellipse([x - 13, y - 13, x + 13, y + 13], fill=(240, 235, 200), outline=(200, 195, 160))
        moon_note = f"月亮今晚在天空中（高度 {malt:.0f}°，图中淡黄色圆点）"
    d.text((30, 30), f"{day.isoformat()} 22:00 CST", font=load_font(24), fill=(190, 205, 230))
    d.text((30, S - 40), "Ref 35N 120E", font=load_font(20), fill=(130, 145, 175))

    out_dir = f"sky/{day:%Y}/{day:%m}"
    os.makedirs(out_dir, exist_ok=True)
    rel = f"{out_dir}/{day.isoformat()}.png"
    img.save(rel)

    const_names = "、".join(NAMES[a] for a in sorted(visible_const)[:14])
    readme = open("README.md", encoding="utf-8").read()
    today_block = (f"![今晚星图]({rel})\n\n"
                   f"今晚 22:00（东八区，参考点 35°N, 120°E）可见亮星约 {vis_stars} 颗（星等 ≤ 4.2）。\n\n"
                   f"主要可见星座：{const_names}。\n\n{moon_note}。星图中心为天顶，北在上、东在左（仰望星空的视角）。")
    import re
    block = f"<!-- STARMAP:START -->\n{today_block}\n<!-- STARMAP:END -->"
    if "<!-- STARMAP:START -->" in readme:
        readme = re.sub(r"<!-- STARMAP:START -->.*?<!-- STARMAP:END -->", block, readme, flags=re.S)
    elif "\n## 归档\n" in readme:
        readme = readme.replace("\n## 归档\n", f"\n## 当晚星图\n\n{block}\n\n## 归档\n", 1)
    else:
        readme = readme.rstrip() + f"\n\n## 当晚星图\n\n{block}\n"
    arch = []
    for root, _, files in os.walk("sky"):
        for fn in files:
            if fn.endswith(".png"):
                arch.append(os.path.join(root, fn).replace(os.sep, "/"))
    arch_lines = "\n".join(f"- [{p.split('/')[-1][:-4]}]({p})" for p in sorted(arch, reverse=True))
    archive_block = f"<!-- STARMAP_ARCHIVE:START -->\n{arch_lines}\n<!-- STARMAP_ARCHIVE:END -->"
    if "<!-- STARMAP_ARCHIVE:START -->" in readme:
        readme = re.sub(r"<!-- STARMAP_ARCHIVE:START -->.*?<!-- STARMAP_ARCHIVE:END -->",
                        archive_block, readme, flags=re.S)
    elif "\n## 怎么生成的\n" in readme:
        readme = readme.replace("\n## 怎么生成的\n", f"\n### 星图归档\n\n{archive_block}\n\n## 怎么生成的\n", 1)
    else:
        readme = readme.rstrip() + f"\n\n### 星图归档\n\n{archive_block}\n"
    open("README.md", "w", encoding="utf-8").write(readme)
    print(f"{day}: {vis_stars} stars visible, constellations {len(visible_const)} -> {rel}")

if __name__ == "__main__":
    main()
