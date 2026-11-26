# A6 score-target arithmetic. Inputs VERIFIED: Safe raw/score (BASELINE_FACTS), A2 fitted maps (F6), coordinator baselines.
safe_raw = dict(PDS=0.8182422891118544, MSE=0.919139672388138, NMAE=0.9533946851790481, FID=0.5048579622032493, REACH=0.13667428900154888, JAC=0.030873446092457384)
safe_sc  = dict(PDS=0.7055452226407756, MSE=0.07235598204369464, NMAE=0.07811084553141982, FID=-0.02638991473111194, REACH=0.06542666554000258, JAC=0.0015570331994762172)
# Map 1: A2 local fit, score = beta*(raw - zero)
fit = dict(PDS=(2.2132,0.4994), MSE=(-1.0528,0.9879), NMAE=(-1.8827,0.9950), FID=(3.3490,0.5128), REACH=(1.1299,0.0789), JAC=(2.7913,0.0303))
# Map 2: anchored at Safe point: slope from coordinator baselines b (score 0 at b)
base = dict(PDS=0.383, MSE=0.991, NMAE=1.034, FID=0.515, REACH=0.076, JAC=0.029)
def s1(m,r): b,z=fit[m]; return safe_sc[m] + b*(r-safe_raw[m])  # anchored at Safe with A2 slope
def s2(m,r): b=base[m]; return safe_sc[m]*(r-b)/(safe_raw[m]-b)
def overall(raw, f): return sum(f(m,raw[m]) for m in raw)/6
print("Safe overall check", sum(safe_sc.values())/6)
scen = dict(safe_raw); scen.update(MSE=0.75, REACH=0.22, FID=0.515, PDS=0.81)
for name,f in [("A2-slope",s1),("baseline-anchored",s2)]:
    print(name, "user scenario Overall=%.4f"%overall(scen,f), {m:round(f(m,scen[m])-safe_sc[m],4) for m in scen})
# what if PDS held at Safe
scen2=dict(scen); scen2['PDS']=safe_raw['PDS']
for name,f in [("A2-slope",s1),("baseline-anchored",s2)]:
    print(name, "scenario with PDS=Safe: %.4f"%overall(scen2,f))
# MSE needed for 0.20 if others at Safe; REACH needed if others at Safe
import math
for name,f in [("A2-slope",s1),("baseline-anchored",s2)]:
    for m in ['MSE','REACH','FID','PDS','NMAE']:
        lo,hi=-2,3
        tgt=0.20
        # solve linear
        r0=safe_raw[m]; d=1e-3
        sl=(f(m,r0+d)-f(m,r0))/d
        need=r0+(tgt-sum(safe_sc.values())/6)*6/sl
        print(name,"alone to reach 0.20:",m,"raw=%.4f"%need)
# Stage-1 PROCEED line 0.175 with MSE only
for name,f in [("A2-slope",s1),("baseline-anchored",s2)]:
    r0=safe_raw['MSE']; sl=(f('MSE',r0+1e-3)-f('MSE',r0))/1e-3
    print(name,"MSE for 0.175:",round(r0+(0.175-0.149434)*6/sl,4),"Overall at MSE .785:",round(0.149434+sl*(0.785-r0)/6,4), "at .75:",round(0.149434+sl*(0.75-r0)/6,4))
# Stage-1 at MSE 0.75 + PDS 0.81 only (no stage 2)
for name,f in [("A2-slope",s1),("baseline-anchored",s2)]:
    sc=dict(safe_raw); sc.update(MSE=0.75,PDS=0.81)
    print(name,"Stage-1 only (MSE .75, PDS .81):",round(overall(sc,f),4))
# top team check
top=dict(PDS=0.849,MSE=0.638,NMAE=0.902,FID=0.520,REACH=0.271,JAC=0.029)
for name,f in [("A2-slope",s1),("baseline-anchored",s2)]:
    print(name,"top-team reconstruct (actual 0.2573):",round(overall(top,f),4))
# MSE linear-regime: 1-MSE ~ 2 c sqrt(B/E); required c ratio
print("c ratio for MSE .75:",(1-0.75)/(1-safe_raw['MSE']), " for .785:",(1-0.785)/(1-safe_raw['MSE']), " top .638:",(1-0.638)/(1-safe_raw['MSE']))
# A4 MSE proxy = 1 - cE^2 (optimal scale). 20% reduction needs cE_new^2 >= 0.2+0.8 cE_safe^2
for cs in [0.05,0.07,0.1,0.15,0.2,0.3]:
    cn=math.sqrt(0.2+0.8*cs*cs)
    print("proxy gate: cE_safe=%.2f -> cE_new>=%.3f (ratio %.1fx); official-MSE implied if k const: %.3f"%(cs,cn,cn/cs, 1-(1-safe_raw['MSE'])*cn/cs))
# conversely: official MSE .785 needs ratio 2.65 -> proxy reduction
for cs in [0.05,0.07,0.1,0.15,0.2]:
    cn=cs*(1-0.785)/(1-safe_raw['MSE'])
    print("MSE .785 at cE_safe=%.2f -> cE_new=%.3f -> proxy rel. reduction %.1f%%"%(cs,cn,100*((1-cs*cs)-(1-cn*cn))/(1-cs*cs)))
