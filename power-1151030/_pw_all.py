# 台電各縣市再生能源可併網容量（全國 ZIP 解開後的資料夾）→ hwanan-terrain power/ 格網檔
import csv, json, math, os, sys
from collections import defaultdict
SRC, OUT = sys.argv[1], sys.argv[2]
CODES = {  # 前五個沿用既有代號
 'KAOHSIUNG':('KA',['高雄市']),'PINGTUNG':('PI',['屏東縣']),'TAINAN':('TA',['臺南市']),
 'TAIPEI':('TP',['臺北市']),'TAOYUAN':('TY',['桃園市']),
 'NEWTAIPEI':('NP',['新北市']),'KEELUNG':('KL',['基隆市']),'YILAN':('YL',['宜蘭縣']),
 'HSINCHU':('HC',['新竹縣','新竹市']),'MIAOLI':('ML',['苗栗縣']),'TAICHUNG':('TC',['臺中市']),
 'CHANGHUA':('CH',['彰化縣']),'NANTOU':('NT',['南投縣']),'YUNLIN':('YU',['雲林縣']),
 'CHIAYI':('CY',['嘉義縣','嘉義市']),'HUALIEN':('HL',['花蓮縣']),'TAITUNG':('TT',['臺東縣'])}
a=6378137.0; f=1/298.257222101; e2=f*(2-f); k0=0.9999; lon0=math.radians(121); FE=250000
n=f/(2-f); A=a/(1+n)*(1+n*n/4+n**4/64)
d1=n/2-2*n*n/3+37*n**3/96; d2=n*n/48+n**3/15; d3=17*n**3/480
def tm2(x,y):
    xi=y/(k0*A); eta=(x-FE)/(k0*A)
    xp=xi-sum(d*math.sin(2*j*xi)*math.cosh(2*j*eta) for j,d in ((1,d1),(2,d2),(3,d3)))
    ep=eta-sum(d*math.cos(2*j*xi)*math.sinh(2*j*eta) for j,d in ((1,d1),(2,d2),(3,d3)))
    chi=math.asin(math.sin(xp)/math.cosh(ep))
    lat=chi+(e2/2+5*e2**2/24+e2**3/12)*math.sin(2*chi)+(7*e2**2/48+29*e2**3/240)*math.sin(4*chi)+(7*e2**3/120)*math.sin(6*chi)
    lon=lon0+math.atan2(math.sinh(ep),math.cos(xp))
    return math.degrees(lon),math.degrees(lat)
def t67(x,y):  # 內政部 TWD67→TWD97 近似公式
    A_,B_=0.00001549,0.000006521
    return x+807.8+A_*x+B_*y, y-248.6+A_*y+B_*x
cells=defaultdict(lambda:{'fd':[],'ix':{},'p':[]}); cap={}; cty=[]; cnt={}; nf={}; xref=0
for key,(code,names) in CODES.items():
    cap[code]={r['FEEDER'].strip():float(r['CAPACITY']) for r in csv.DictReader(open(f'{SRC}/{key}_capacity.csv',encoding='utf-8-sig')) if r['CAPACITY'].strip()}
owner={}
for c,d in cap.items():
    for f in d: owner.setdefault(f,[]).append(c)
for key,(code,names) in CODES.items():
    k=0
    for r in csv.DictReader(open(f'{SRC}/{key}_tr_feeder.csv',encoding='utf-8-sig')):
        try: x=float(r['X']); y=float(r['Y'])
        except: continue
        if not(100000<x<400000 and 2400000<y<2800000): continue
        lo,la=tm2(*t67(x,y)); c=cells[f'{math.floor(lo*20)}_{math.floor(la*20)}']; fe=r['FEEDER'].strip(); oc=code if fe in cap[code] or len(owner.get(fe,[]))!=1 else owner[fe][0]; xref+=oc!=code; fd=oc+':'+fe
        if fd not in c['ix']: c['ix'][fd]=len(c['fd']); c['fd'].append(fd)
        c['p']+= [round(lo*1e5),round(la*1e5),c['ix'][fd]]; k+=1
    cty+=names; cnt[key]=k; nf[key]=len(cap[code])
os.makedirs(OUT,exist_ok=True)
for kk,c in cells.items(): json.dump({'fd':c['fd'],'p':c['p']},open(f'{OUT}/{kk}.json','w'),separators=(',',':'))
idx={'cells':sorted(cells),'cap':cap,
 'grid':'0.05 度格網，鍵值 floor(經度*20)_floor(緯度*20)；p 為 [經度*1e5, 緯度*1e5, 饋線索引] 三個一組',
 'note':'變壓器所屬饋線在本縣市容量表查不到、但只出現在另一縣市容量表時，改用該縣市代號（跨縣市饋線）；兩邊都查不到的饋線沒有容量值',
 'coords':'TWD67 TM2 以內政部近似公式轉 TWD97，再轉 WGS84，誤差約數公尺',
 'source':'台灣電力公司全國各縣市再生能源可併網容量（政府資料開放平臺 dataset 161874），政府資料開放授權條款第 1 版；檔案日期 115 年 10 月 30 日，115 年 12 月 21 日取得',
 'date':'台電 115 年 10 月 30 日資料','counties':list(CODES),'cty':cty}
json.dump(idx,open(f'{OUT}/index.json','w'),ensure_ascii=False,separators=(',',':'))
print('跨縣市補對容量的變壓器',xref);print(len(cells),'cells',sum(cnt.values()),'transformers',sum(nf.values()),'feeders'); print(cnt)
