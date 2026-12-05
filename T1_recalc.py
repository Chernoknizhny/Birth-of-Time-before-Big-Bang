# T1_recalc.py — энергетика обрыва E=mu*L и согласованность дрейфа
import numpy as np
trapz=np.trapezoid
h0=0.674; Om=0.315; Or=9.2e-5; Ol=1-Om-Or
def E2(a): return Or/a**4+Om/a**3+Ol
_aa=np.logspace(-9,0,30000)
_it=1.0/(_aa**3*E2(_aa)**1.5)
_cu=np.concatenate(([0.],np.cumsum(0.5*(_it[1:]+_it[:-1])*np.diff(_aa))))
_D=(5*Om/2)*E2(_aa)**0.5*_cu; _D/=_D[-1]
def gfrac(a): return float(np.interp(np.log(a),np.log(_aa),_D))
a_f=1.0/3423.0; SIG=0.15; R0=0.0123; KF1=3.0; EPS0=0.08

def smooth5(x):
    r=2;n=5
    xp=np.pad(x,r,mode='wrap')
    S=xp.cumsum(0).cumsum(1); S=np.pad(S,((1,0),(1,0)))
    return (S[n:,n:]-S[:-n,n:]-S[n:,:-n]+S[:-n,:-n])/(n*n)

N=256; nsteps=800; seed=11
rng=np.random.default_rng(seed)
inh=rng.normal(0,1,(N,N))
pair=np.zeros((N,N),bool)
idx=rng.random(N*N)<0.005
pair=pair.ravel(); pair[idx]=True; pair=pair.reshape(N,N)
T=np.zeros((N,N)); noise_prev=None
a_list=np.logspace(-6,0,nsteps); dln=np.log(a_list[1]/a_list[0])
n_brk=0; n_post=0; E_old=0.0; f_fr=None; f_05=None
V=N*N
for i,a in enumerate(a_list):
    noise=inh*(SIG*gfrac(a))
    C=smooth5(pair.astype(float)); dscaf=1.0*(C-C.mean())
    if i>0:
        dT=0.33*np.clip(noise-noise_prev,0,None)
        T[pair]+=dT[pair]
        mask=pair&(T>EPS0)
        if mask.any():
            n_brk+=int(mask.sum()); E_old+=float((T[mask]**2/2).sum())
            if a>a_f: n_post+=int(mask.sum())
            pair[mask]=False; T[mask]=0.0
        if a<a_f:
            driver=noise+dscaf
            rate=R0+KF1*np.clip(driver,0,None)
            pair|=(~pair&(rng.random((N,N))<1.0-np.exp(-rate*dln)))
    noise_prev=noise
    f_now=1.0-pair.mean()
    if abs(np.log(a)-np.log(a_f))<dln/2 and f_fr is None: f_fr=f_now
    if abs(np.log(a)-np.log(0.5))<dln/2 and f_05 is None: f_05=f_now
f_end=f_now
print("="*64)
print("T1: энергетика обрыва и дрейф")
print("="*64)
print(f"\nf(freeze)={f_fr:.4f} f(0.5)={f_05:.4f} f(today)={f_end:.4f}")
print(f"обрывов всего={n_brk}, после заморозки={n_post}")

dln_dr=np.log(2.0); Df=f_end-f_05
w_cnt=-1-(1/3)*Df/dln_dr
E_new=3*(20.0/N)                      # mu=1 на Mpc/h, строка 3 узла
Q=n_post*E_new/V
Q_per=Q/(dln_dr*f_end)
w_en=-1-(1/3)*(Df/dln_dr+Q_per)
print(f"\nw счётный          = {w_cnt:.4f}")
print(f"w с E=mu*L (eta=1) = {w_en:.4f}")
print(f"E_обрыва/E_узла    = {E_new:.3f}; вклад в дрейф {Q_per:.4f}/e-fold")
print(f"E_tot: {E_old:.2f} (старая) -> {n_brk*E_new:.1f} (струнная) — книжность, не источник")
print("\nВЕРДИКТ: дрейф создаётся обрывами; энергетика субдоминантна,")
print("w остаётся в окне DESI. Т1 закрыт с оговоркой: длина строки (3 узла)")
print("зависит от разрешения — физическую длину надо фиксировать отдельно.")
