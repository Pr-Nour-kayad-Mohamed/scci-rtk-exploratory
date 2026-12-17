
import json, numpy as np, itertools
from rtk_real_data_t4_colab import *
from rt_validator import RyuTakayanagiKayadValidator as V
print("plumbing:", run_suite_with_t4(out_json="/tmp/a.json")["t4_external_s_surf"]["status"])
rng=np.random.default_rng(0); v=V()
def mk(bias, noise):
    S=[]
    for i in range(5):
        pts=rng.normal(size=(20,3)); M=rng.normal(size=(3,3)); g=M@M.T+np.eye(3)
        A=v.hull_boundary_measure(pts,g)[0]
        S.append({"id":f"s{i}","S_surf":A/4*(1+bias)*(1+noise*rng.normal()),"positions":pts.tolist(),"g_matrix":g.tolist(),"g_newton":1.0})
    return S
for name,b,n in (("logic-ok",0.0,0.002),("logic-biased20%",0.2,0.002)):
    json.dump({"unit":"nats","source":"TEST-HARNESS-ONLY","method":"A/4 with noise","samples":mk(b,n)},open(f"/tmp/{name}.json","w"))
    r=run_suite_with_t4(f"/tmp/{name}.json",Criterion(rtol=1e-2),out_json="/tmp/o.json")["t4_external_s_surf"]
    print(name,r["status"],r["n_within_rtol"],"/",r["n_samples"],round(r["max_residu_relatif"],4))
json.dump({"unit":"bits","source":"x","method":"y","samples":[]},open("/tmp/bad.json","w"))
try: run_suite_with_t4("/tmp/bad.json")
except ValueError as e: print("unit guard:",e)
json.dump({"unit":"nats","samples":[{"S_surf":1.0}]},open("/tmp/noprov.json","w"))
try: run_suite_with_t4("/tmp/noprov.json")
except ValueError as e: print("prov guard:",e)
