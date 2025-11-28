
from math import floor

def jd_from_utc(y, m, d, h, mi, s): # Julian Date로 변환
    if m <= 2:
        y -= 1
        m += 12
    A = floor(y/100)
    B = 2 - A + floor(A/4)
    jd0 = floor(365.25*(y+4716)) + floor(30.6001*(m+1)) + d + B - 1524.5
    frac = (h + mi/60 + s/3600)/24
    return jd0 + frac

def gmst_hours(jd):
    # d = days since J2000.0 (fractional)
    d = jd - 2451545.0
    gmst = 18.697374558 + 24.06570982441908 * d  # hours
    return gmst % 24


def lst_from_lt(y, m, d, h, mi, s, tz_offset_hours, lon_deg):
    h_utc = h - tz_offset_hours
    while h_utc < 0:
        h_utc += 24
        d -= 1
        if d == 0: ## 일자 뒤로가기 예외처리
            m -= 1
            if m == 0:
                m = 12
                y -= 1
            if m in (1,3,5,7,9,11):
                d = 31
            elif m in (4,6,8,10,12):
                d = 30
            else:
                leap = (y%4==0 and (y%100!=0 or y%400==0))
                d = 29 if leap else 28
    while h_utc >= 24: ## 일자 앞으로 가기 예외처리 (시간대가 UTC-x 인 경우.)
        h_utc -= 24
        d += 1
        md = 31 if m in (1,3,5,7,8,10,12) else (30 if m in (4,6,9,11) else (29 if (y%4==0 and (y%100!=0 or y%400==0)) else 28))
        if d > md:
            d = 1
            m += 1
            if m > 12:
                m = 1
                y += 1
    jd = jd_from_utc(y, m, d, h_utc, mi, s)
    gmst = gmst_hours(jd)
    lst = (gmst + lon_deg/15.0) % 24
    return lst

def hms_from_hours(x):
    h = int(x)
    m = int((x - h)*60)
    s = (x - h - m/60)*3600
    return h, m, s

if __name__ == "__main__":
    y,m,d,h,mi,s = 2025,9,22,21,0,0
    tz = 9
    lon = 127.30
    lst = lst_from_lt(y,m,d,h,mi,s,tz,lon)
    hh,mm,ss = hms_from_hours(lst)
    print(f"LST = {hh:02d}:{mm:02d}:{ss:05.2f}")
