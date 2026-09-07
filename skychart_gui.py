import os
import sys
import tkinter as tk
from tkinter import filedialog, messagebox  #exe 파ㄹ의 UI를 위한 tkinter 모듈

import numpy as np
import matplotlib
matplotlib.use("Agg") 
import matplotlib.pyplot as plt

from lst_converter import lst_from_lt # LST 계산을 위한 함수, 작년에 만들어둠


def resource_path(name):
    if hasattr(sys, "_MEIPASS"): # exe 파일을 만들때 경로를 찾는 함수
        return os.path.join(sys._MEIPASS, name)
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), name)


def mag_to_size(m): # 별의 등급을 점의 크기로 변환한다. 등급이 낮을수록 크기는 커진다. (나중에 exe에서 변경하게 하면 좋을듯)
    m = np.asarray(m)
    return np.select(
        [m <= 0.5, m <= 1.5, m <= 2.5, m <= 3.5, m <= 4.5, m <= 5.5],
        [20, 10, 5, 3, 0.5, 0.2],
        default=0.04 # 너무어두운 별은 먼지만하게 (너무 작아서 사실상 안보인다 / 한계등급을 5.5 등급 이상으로 하면 5.5보다 어두운 별들도 보이긴 하는데 모두 같은 크기인 0.04로 작게 톨일되어 표시된다.)
    )


def normalize(v): # 정규화.
    n = np.linalg.norm(v)
    return v / n


def read_hipparcos(path): #hip_data.txt 파일에 있는 히파르코스 별 데이터를 읽는다
    hip,ra,dec,vmag = [], [],[],[]

    with open(path,"r", encoding= "utf-8") as file:
        in_data = False

        for line in file:
            if line.startswith("--------"):
                in_data =True
                continue

            if "END OF THE DATA" in line:
                break

            if not in_data:
                continue

            parts = [p.strip() for p in line.rstrip("\n").split(";")]

            if len(parts) < 10:
                continue

            if parts[1] == "" or parts[5] == "" or parts[8] == "" or parts[9] == "":
                continue

            hip.append( int(parts[1]))
            ra.append( float(parts[8]) )
            dec.append( float(parts[9]) )
            vmag.append( float(parts[5]) ) # 숫자가 헷갈린다 조심!!

    return np.array(hip),np.array(ra),np.array(dec), np.array(vmag) # 순서대로 HIP 번호, 적경, ㅓㅈㄱ위 겉보기등급을 반환한다. numpy의 array 형식


def equatorial_unit_vectors(ra_deg,dec_deg): #적도좌효의 단위벡터(정규기저)를 계산한다.
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    return np.vstack([
        np.cos(dec) * np.cos(ra),
        np.cos(dec) * np.sin(ra),
        np.sin(dec)
    ])


def observer_basis(lat_deg, lst_hours): # 관측자의 위경도 좌표를 이용하여 관측자 기준의 정규직교기저를 계산한다. 이때 천저 방향이 z, 동쪽이 x, 북쪽이 y가 되도록 잡는다.
    phi = np.deg2rad(lat_deg)
    theta = np.deg2rad(lst_hours * 15)

    east = np.array([-np.sin(theta), np.cos(theta), 0.0])
    north = np.array([-np.sin(phi) * np.cos(theta), -np.sin(phi) * np.sin(theta), np.cos(phi)])
    zenith = np.array([np.cos(phi) * np.cos(theta), np.cos(phi) * np.sin(theta), np.sin(phi)])

    return np.vstack([east, north, zenith]) # vstack이용, 각 기저는 행벡터로 나온다. 이걸 쌓아서 3x3 행렬로 만듦


def view_direction(alt_deg, az_deg): # 사용자가 입력한 지평좌표계 방향으로 시야 방향의 방향벡터 계산
    alt = np.deg2rad(alt_deg)
    az = np.deg2rad(az_deg)

    return np.array([
        np.cos(alt) *np.sin(az),
        np.cos(alt) * np.cos(az),
        np.sin(alt)
    ])


def view_basis(view_dir): # 시야 방향 기준의 정규직교기저 계산
    w = normalize(view_dir) # 근데 이미 정규화 되어있지 않나? 어차피 1일텐데 뺄까?
    tmp = np.array([0.0, 0.0, 1.0])

    if abs(np.dot(w, tmp)) > 0.99:
        tmp = np.array([0.0, 1.0, 0.0])

    u = normalize(np.cross(w, tmp))
    v = -np.cross(w, u)  # 중요!! 실제 관측자의 시야에서 북쪽 시계방향 90도가 서쪽이 되도록 v를 잡아야 한다. 이걸 안하면 자오선 기준으로 성도가 반전된다. 

    return np.vstack([u, v, w])


def stereographic_from_antiview(local_vecs, V, R): # 평사도법(stereographic projection)으로 별의 위치를 화면에 투영
    p = V @ local_vecs # @는 행렬을 곱하는 행렬곱 연산자이다. local_vecs는 관측자 기준의 별 위치벡터이다. V는 시야방향으로 유도한 기저이다. V의 행이 기저벡터라 순서가 저렇게 됨.

    x0 = p[0]
    y0 = p[1]
    z0 = p[2] # x,y,z좌표로 쪼개어 저장

    denom = 1 + z0 # 평사도법을 구현하기 위한 분모 부분이다. 분모가 영어로 denomiator라고 한다.
    ok = denom > 1e-8 #분모가 너무 작은 경우 0으로 판정한다. 이런 경우가 생길지는 따져봐야겠으나 혹시 모르지

    x = R * x0 / denom #평사도법 구현.
    y = R * y0 / denom

    return x, y, ok #ok 는 이 값이 유효한지 나타내는 불리안이다. T/F


def make_horizon(n=3000): # 점 3000개 지평선
    t = np.linspace(0, 2 * np.pi, n) # 0부터 2ㅠ까지 n등분한 점의 theta 값

    return np.vstack([ # 그 점들을 이용해서 지평선 좌표를 계산한다. 시야 변홚 이전이므로 그냥 원이다. z좌표는 (짚ㅕㄴ선이므로) 0으로 고정
        np.cos(t),
        np.sin(t),
        np.zeros_like(t)
    ])


def break_curve(x, y, max_jump): # 지평선을 만들 때 점들을 직선으로 이어서 만드는데, 지평선이 시야를 벗어날 때는 끝점 사이까지 이어버리기 때문에 선이 화면을
    if len(x) == 0:              # 가로지르는 문제를 해결한다. 점 사이의 거리가 max_jump보다 크면 그 사이에 NaN을 넣어서 선이 끊어지도록 한다.
        return x, y

    x2 = [x[0]]
    y2 = [y[0]]

    for i in range(1, len(x)):
        d = np.hypot(x[i] - x[i - 1], y[i] - y[i - 1])
        if d > max_jump:
            x2.append(np.nan)
            y2.append(np.nan)
        x2.append(x[i])
        y2.append(y[i])

    return np.array(x2), np.array(y2)


def generate_skychart(year, month, day, h, m, s, lati, longi, timezone, R, limited_mag, view_alt_deg, view_az_deg, out_dir): # 성도를 생성하는 함수.
    hip_path = resource_path("hip_data.txt") # 데이터 경로 설정
    HIP, RA, DEC, Vmag = read_hipparcos(hip_path)

    LST_hours = lst_from_lt(year, month, day, h, m, s, timezone, longi) #지방항성시 계산

    star_vecs= equatorial_unit_vectors(RA,DEC) 
    obs_basis = observer_basis(lati, LST_hours)
    local = obs_basis @ star_vecs # 관측자 기주누 별 위치 벡터

    view_dir = view_direction(view_alt_deg, view_az_deg)
    V = view_basis(view_dir)

    x_all, y_all,proj_visible = stereographic_from_antiview(local, V, R)

    above_horizon = local[2] >= 0
    bright_enough = Vmag <=limited_mag
    inside_screen = x_all**2 + y_all**2 <= R**2 # 시야 안에 있는 별만 그린다
    visible = above_horizon & bright_enough &proj_visible & inside_screen

    x = x_all[visible]
    y = y_all[visible]
    sizes = mag_to_size(Vmag[visible])

    horizon = make_horizon()
    hx_all,hy_all,h_ok = stereographic_from_antiview(horizon, V, R)
    inside_horizon_screen = hx_all**2+hy_all**2<=R**2 # 시야 안에 있눈 지평선만 그린다
    mask_h = h_ok & inside_horizon_screen

    hx = hx_all[mask_h]
    hy = hy_all[mask_h]
    hx, hy = break_curve(hx, hy, max_jump=5)

    theta = np.linspace(0, 2 * np.pi, 1000)
    circle_x = R * np.cos(theta)
    circle_y = R * np.sin(theta)

    fig, ax = plt.subplots(figsize=(6, 6), dpi=200)
    ax.plot(circle_x,circle_y,"-",color = "black",lw  = 1.5)
    ax.plot(hx, hy, "-", color="black", lw=1.0)
    ax.scatter(x, y, s=sizes, c="black", edgecolors="none")
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-R * 1.05,R * 1.05)
    ax.set_ylim(-R * 1.05,R * 1.05)
    ax.set_xticks([])
    ax.set_yticks([])

    for spine in ax.spines.values():
        spine.set_visible(False)

    footer_text = (
        f"Date: {year}-{month:02d}-{day:02d}  "
        f"Time: {h:02d}:{m:02d}:{s:02d} UTC{timezone:+d}  "
        f"Lat: {lati:.2f}°, Lon: {longi:.2f}°\n"
        f"LST: {LST_hours:.3f} h  "
        f"View alt: {view_alt_deg:.1f}°, az: {view_az_deg:.1f}°  "
        f"Limit mag: {limited_mag:.2f}  "
    )

    fig.text(
        0.5, 0.025,
        footer_text,
        ha="center",
        va="bottom",
        fontsize=6
    )

    lat_str = f"{abs(lati):.2f}{'N' if lati >= 0 else 'S'}"
    lon_str = f"{abs(longi):.2f}{'E' if longi >= 0 else 'W'}"
    time_str = f"{year}{month:02d}{day:02d}_{h:02d}{m:02d}"
    fname =f"skychart_{lat_str}_{lon_str}_{time_str}_view_{view_alt_deg}_{view_az_deg}.png" #파일명 형식
    outpath = os.path.join(out_dir, fname)

    plt.savefig(outpath, dpi=600, bbox_inches="tight", pad_inches=0.05)
    plt.close()

    return outpath


class App:
    def __init__(self, root):
        self.root = root
        self.root.title("Skychart Generator") #제목!
        self.entries = {}
        self.out_dir = tk.StringVar(value=os.getcwd()) # 폴더 선택을 위한 변수 기본값

        title = tk.Label(
            root,
            text="Skychart Generator",
            font=("맑은 고딕", 14, "bold")
        )
        title.grid(row = 0,column =  0,columnspan = 3,pady = (8,12)) # 위치설정 형식이다.

        fields = [ # 기본적으로 입력되어있는 필드. IOAA 2026 대회 장소 일시와 맞췄다
        ("year","2026"),
        ("month","09"),
        ("day","25"),
        ("hour","21"),
        ("minute","00"),
        ("second","00"),
        ("latitude","21.0285"),
        ("longitude","105.8542"),
        ("timezone","7"),
        ("limited_mag", "6.00"),
        # ("R", "200"), 안씀
        ("view_alt_deg", "90"),
        ("view_az_deg","0")
        ]
        for i, (name, default) in enumerate(fields, start=1):
            tk.Label(root, text=name).grid(row=i, column=0, sticky="e", padx=5, pady=3)
            ent = tk.Entry(root, width=20)
            ent.insert(0, default)
            ent.grid(row=i, column=1, padx=5, pady=3)
            self.entries[name] = ent

        row = len(fields) + 1 # row가 1부터 시작했으니까 1을 추가
        tk.Label(root, text="folder").grid(row=row, column=0, sticky="e", padx=5, pady=3)
        tk.Entry(root, textvariable  =self.out_dir, width=35).grid(row=row,column=1, padx=5, pady=3)
        tk.Button(root,text="Browse", command=self.browse).grid(row=row,column=2, padx=5, pady=3)
        tk.Button(root,text="Generate", command = self.run).grid(row=row + 1,column=0,columnspan=3, pady=10)

    def browse(self):
        path = filedialog.askdirectory()
        if path:
            self.out_dir.set(path)

    def run(self):
        vals = {k: self.entries[k].get().strip() for k in self.entries}
        outpath = generate_skychart(
            int(vals["year"]), 
            int(vals["month"]), 
            int(vals["day"]),
            int(vals["hour"]), 
            int(vals["minute"]), 
            int(vals["second"]),
            float(vals["latitude"]), 
            float(vals["longitude"]), 
            int(vals["timezone"]),
            float(200), 
            float(vals["limited_mag"]),
            float(vals["view_alt_deg"]), float(vals["view_az_deg"]),
            self.out_dir.get()
        )
        messagebox.showinfo("완료", f"성도 저장 완료:\n{outpath}")


root = tk.Tk()

icon_path = resource_path("kao_logo.ico")
if os.path.exists(icon_path):
    root.iconbitmap(icon_path)

app = App(root)

title_label = tk.Label(
root,
text="초기 입력: 2026년 9월 25일 21:00:00, 베트남 하노이, 천정 방향",
font=("맑은 고딕", 8),
fg="black"
)
title_label.grid(row=16, column=0, columnspan=3, pady=(4, 0))

info_label = tk.Label(
    root,
    text="made by yeomong412 (SASA 10th)", 
    font=("맑은 고딕", 6),
    fg="gray"
)
info_label.grid(row=17, column=0, columnspan=3, pady=(0, 8))

root.mainloop()