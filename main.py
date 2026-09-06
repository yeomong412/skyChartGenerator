import numpy as np
import os
from lst_converter import lst_from_lt, hms_from_hours
import matplotlib.pyplot as plt

HIP, RA, DEC, Vmag = [], [], [], [] #data 저장 리스트
sizes = []
year, month, day, h, m, s, lati, longi = 2026, 10, 14, 22, 00, 00, 89.99, 0 #21.0245, 105.8412
R = 200
limited_mag = 6.00

def mag_to_size(m):  
    if m <= 0.5: return 20.0   # 0–0.5등
    if m <= 1.5: return 10.0   # 1등대
    if m <= 2.5: return 5.0   # 2등대
    if m <= 3.5: return 3.0   # 3등대
    if m <= 4.5: return 0.5   # 4등대
    if m <= 5.5: return 0.2    # 5등대
    return 0.04                # 6등대

def linear_map(value, vmin, vmax, smin, smax):
    return smin + (value - vmin) / (vmax - vmin) * (smax - smin)

def cal_altitude(ra, dec, phi, HA):
    h = np.arcsin(np.sin(np.deg2rad(phi)) * np.sin(dec) + np.cos(np.deg2rad(phi)) * np.cos(dec) * np.cos(np.deg2rad(HA * 15)))
    return h


def cal_azimuth(dec, phi, h, HA): 
    phi = np.deg2rad(phi)
    h   = np.deg2rad(h)
    H   = np.deg2rad(HA * 15.0)  
    cosh = np.cos(h)
    # 0으로 나눔 방지
    eps = 1e-12
    cosh = np.where(np.abs(cosh) < eps, np.sign(cosh)*eps, cosh)

    sinA = -np.cos(dec) * np.sin(H) / cosh
    cosA = (np.sin(dec) - np.sin(phi) * np.sin(h)) / (np.cos(phi) * cosh)

    sinA = np.clip(sinA, -1.0, 1.0)
    cosA = np.clip(cosA, -1.0, 1.0)

    A = np.arctan2(sinA, cosA)
    A = (A + 2*np.pi) % (2*np.pi)   # 0..2π
    return A

with open('vizier_votable.txt', 'r', encoding='utf-8') as file: #파일 열기
    in_data = False
    for line in file:
        if line.startswith('--------'): # 읽는 시작점
            in_data = True
            continue
        if 'END OF THE DATA' in line: # 읽는 종료점
            break
        if not in_data: # 아무것도 없으면 건너뛰기
            continue

        parts = [p.strip() for p in line.rstrip('\n').split(';')] # 토큰화
        if len(parts) < 6 or not parts[1].strip(): # 모자란 애들은 빼기
            continue
        if parts[1] == '' or parts[8] == '' or parts[9] == '' or parts[5] == '': # 뭐 하나 빠져도 제외
            continue

        HIP.append(parts[1]) #리스트 안에 ㄴ넣기
        RA.append(parts[8])  # ..
        DEC.append(parts[9]) # ..
        Vmag.append(parts[5])# ..

HIP = list(map(int, HIP))     # int로 mapping
RA = list(map(float, RA))     # float으로 mapping 
DEC = list(map(float, DEC))   # ..
Vmag = list(map(float, Vmag)) # ..

RA_rad, DEC_rad = list(map(np.deg2rad, RA)), list(map(np.deg2rad, DEC)) # 각도를 rad으로 변환

Altitude_rad_draw, Azimuth_rad_draw = [], []
x, y =[], []
RA_draw, DEC_draw = [], []

RA_hours_draw = []
Vmag_draw = []

for i in range(len(HIP)):
    if Vmag[i] <= limited_mag and cal_altitude(RA_rad[i], DEC_rad[i], lati, (lst_from_lt(year, month, day, h, m, s, 7, longi) - RA[i]/15) % 24.0) >=0:
        RA_draw.append(RA_rad[i])
        DEC_draw.append(DEC_rad[i])
        RA_hours_draw.append(RA[i] / 15.0)  # deg → hour
        Vmag_draw.append(Vmag[i])

LST_hours = lst_from_lt(year, month, day, h, m, s, 7, longi)
if LST_hours is None:
    raise ValueError("lst_from_lt가 None을 반환함. 입력(날짜/시간/경도/시간대)을 확인.")

for i in range(len(RA_draw)):
    HA_hours = (LST_hours - RA_hours_draw[i]) % 24.0

    Altitude_rad = cal_altitude(RA_draw[i], DEC_draw[i], lati, HA_hours)
    Altitude_rad_draw.append(Altitude_rad)

    Altitude_deg = np.rad2deg(Altitude_rad)
    Azimuth_rad = cal_azimuth(DEC_draw[i], lati, Altitude_deg, HA_hours)
    Azimuth_rad_draw.append(Azimuth_rad)

    x.append(-R * np.cos(Altitude_rad) / (1 + np.sin(Altitude_rad)) * np.sin(Azimuth_rad)) #평사도법 투영
    y.append(R * np.cos(Altitude_rad) / (1 + np.sin(Altitude_rad)) * np.cos(Azimuth_rad))

    sizes.append(mag_to_size(Vmag_draw[i]))

# 원 좌표 생성
theta = np.linspace(0, 2*np.pi, 500)
circle_x = R * np.cos(theta)
circle_y = R * np.sin(theta)

# 그래프 그리기
fig, ax = plt.subplots(figsize=(6,6), dpi=200)

# 지평선 원 (검은색)
ax.plot(circle_x, circle_y, '-', color='black', lw=1.5)

# 별 점
ax.scatter(x, y, s=sizes, c='black', edgecolors='none')

# 보기 좋게 설정
ax.set_aspect('equal', adjustable='box')

# ===== 축/눈금/테두리 제거 =====
ax.set_xticks([])
ax.set_yticks([])
for spine in ax.spines.values():
    spine.set_visible(False)

# 그래프 맨 아래 텍스트 추가
footer_text = "Northern Hemisphere"
"""
" Hanoi, Vietnam \n date: {}-{:02d}-{:02d} {:02d}:{:02d}:{:02d} (UTC+7), position: {:.2f}°{}, {:.2f}°{}".format(
    year, month, day, h, m, s, abs(lati), 'N' if lati >= 0 else 'S', abs(longi), 'E' if longi >= 0 else 'W'
)"""
fig.text(0.5, 0.02, footer_text, ha='center', fontsize=10)

lat_str = f"{abs(lati):.2f}{'N' if lati>=0 else 'S'}"
lon_str = f"{abs(longi):.2f}{'E' if longi>=0 else 'W'}"
time_str = f"{year}{month:02d}{day:02d}_{h:02d}{m:02d}"

fname = f"2026kao_skychart_{lat_str}_{lon_str}_{time_str}.png"
outpath = os.path.join(os.getcwd(), fname)

ax.set_xticks([])
ax.set_yticks([])
for spine in ax.spines.values():
    spine.set_visible(False)

plt.savefig(outpath, dpi=600, bbox_inches='tight', pad_inches=0.05)
plt.close()

print("성도 저장 완료:", outpath)
