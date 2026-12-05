"""Dimensioning and modeled inertia of a passive product-spring apparatus. No measured data."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patches
import numpy as np
from scipy.integrate import solve_ivp

L,KY=.100,120.
G=KY/L**2
MX,MW=.320,.200
MY,J=.012,1.60e-4
KX,KW=16.,10.
BX,BW=.015,.010
A,B=.030,.018
XMAX,WMAX=.040,.050


def terms(x,w,v,u):
    h=w/L; z=x/L
    direction=np.array([h,z])
    s=L/(L*L+w*w)
    curvature=-2*L*w/(L*L+w*w)**2
    orient=np.array([0.,s])
    mass=np.diag([MX,MW-J/L**2])+MY*np.outer(direction,direction)+J*np.outer(orient,orient)
    inertial=MY*direction*(2*v*u/L)+J*orient*curvature*u*u
    return mass,inertial,s,curvature


def energy(x,w,v,u):
    return ((MX*v*v+(MW-J/L**2)*u*u+MY*((w*v+x*u)/L)**2+
             J*(L*u/(L*L+w*w))**2+KX*x*x+KW*w*w+G*x*x*w*w)/2)


def rhs(t,state):
    x,w,v,u=state[:4]
    mass,inertial,s,curvature=terms(x,w,v,u)
    gradient=np.array([KX*x+G*x*w*w,KW*w+G*x*x*w])
    acc=np.linalg.solve(mass,-gradient-inertial-np.array([BX*v,BW*u]))
    ax,aw=acc
    ay=(w*ax+x*aw+2*v*u)/L
    return [v,u,ax,aw,-G*x*x*w*u,-MY*x/L*ay*u,
            -J*(s*(s*aw+curvature*u*u)-aw/L**2)*u,-BW*u*u,-BX*v*v]


def crossing(t,y):
    return y[1]


def dimensioning(out):
    time=np.linspace(0,6,6001)
    s=solve_ivp(rhs,(0,6),[A,B,0.,0.,0.,0.,0.,0.,0.],t_eval=time,events=crossing,
                method="DOP853",rtol=5e-12,atol=1e-14,max_step=.008)
    assert s.success
    x,w,v,u=s.y[:4]
    total=energy(x,w,v,u)
    energy_residual=np.max(abs(total-total[0]-s.y[7]-s.y[8]))
    rows=[]
    for i,(a,b) in enumerate(zip(s.y_events[0],s.y_events[0][1:])):
        expected=b[4:8]-a[4:8]
        dE=MW*(b[3]**2-a[3]**2)/2
        delta_aux=MY*((b[0]*b[3]/L)**2-(a[0]*a[3]/L)**2)/2
        rows.append(dict(start_s=s.t_events[0][i],end_s=s.t_events[0][i+1],bare_W_energy_change_J=dE,
                         quartic_work_on_W_J=expected[0],follower_inertial_work_on_W_J=expected[1],
                         beam_inertial_work_on_W_J=expected[2],viscous_work_on_W_J=expected[3],
                         endpoint_follower_KE_change_J=delta_aux,work_balance_residual_J=dE-sum(expected)))
    assert energy_residual<2e-12 and max(abs(r["work_balance_residual_J"]) for r in rows)<3e-12
    with (out/"modeled_crossings.csv").open("w",newline="") as fh:
        writer=csv.DictWriter(fh,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    values=dict(status="conditional design calculation, no physical observations",
                constants_SI=dict(L=L,k_s=KY,g=G,M_X=MX,M_W=MW,m_y=MY,J=J,k_X=KX,k_W=KW,
                                  b_X=BX,b_W=BW,release_X=A,release_W=B),
                launch=dict(X_spring_J=KX*A*A/2,W_spring_J=KW*B*B/2,mixed_J=G*A*A*B*B/2,
                            total_J=energy(A,B,0,0),mixed_force_X_N=G*A*B**2,mixed_force_W_N=G*A*A*B,
                            reach_bound_X_m=np.sqrt(2*total[0]/KX),reach_bound_W_m=np.sqrt(2*total[0]/KW)),
                full_rectangle=dict(y_max_m=XMAX*WMAX/L,output_spring_force_N=KY*XMAX*WMAX/L,
                                    max_hold_X_N=KX*XMAX+G*XMAX*WMAX**2,
                                    max_hold_W_N=KW*WMAX+G*XMAX**2*WMAX,
                                    max_aux_KE_fraction_of_W_at_crossing=MY*(XMAX/L)**2/MW),
                predicted_release=dict(max_abs_X_m=np.max(abs(x)),max_abs_W_m=np.max(abs(w)),
                                       max_abs_y_m=np.max(abs(x*w/L)),max_energy_balance_J=energy_residual,
                                       max_abs_follower_transfer_J=max(abs(r["follower_inertial_work_on_W_J"]) for r in rows),
                                       max_abs_quartic_loop_work_J=max(abs(r["quartic_work_on_W_J"]) for r in rows),
                                       full_crossing_intervals=len(rows)))
    (out/"dimensions.json").write_text(json.dumps(values,allow_nan=False,indent=2)+"\n")
    print(json.dumps(values,indent=2))


def schematic(out):
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.4,4.3),gridspec_kw={"width_ratios":[1.45,1]},layout="constrained")
    blue="#19607c";orange="#a84923";dark="#23323c"; gray="#69777c"
    def rail(axis,a,b,color=gray,lw=1.6):
        axis.plot([a[0],b[0]],[a[1],b[1]],color=color,lw=lw,solid_capstyle="round")
    # Plan view, representative exaggerated setting. Left and right pins slide in a
    # single rotating linear rail, which rides on a bearing fixed behind its face.
    slope=.37
    for y in (-20,-16):rail(ax,(-51,y),(59,y))
    for x in (99,103):rail(ax,(x,-27),(x,56))
    for xx in (26,30):rail(ax,(xx,-17),(xx,29),blue)
    ax.add_patch(patches.FancyBboxPatch((19,-23),17,12,boxstyle="round,pad=.3",fc="#dceaf0",ec=blue,lw=1.2))
    ax.add_patch(patches.FancyBboxPatch((95,32),12,11,boxstyle="round,pad=.3",fc="#f6e7de",ec=orange,lw=1.2))
    rail(ax,(-45,-45*slope),(116,116*slope),dark,5)
    for x,c in [(28,blue),(101,orange)]:
        ax.add_patch(patches.Circle((x,x*slope),2.3,fc="white",ec=c,lw=1.6,zorder=5))
    ax.add_patch(patches.Circle((0,0),3.5,fc="white",ec=dark,lw=2,zorder=5))
    ax.plot(0,0,".",color=dark,zorder=6)
    ax.annotate("Fixed pivot\nbehind guide",xy=(-1,1),xytext=(-42,25),fontsize=8,
                arrowprops=dict(arrowstyle="-",color=gray))
    ax.annotate("Follower (X, y)",xy=(29,11),xytext=(32,33),fontsize=8,color=blue,
                arrowprops=dict(arrowstyle="-",color=blue))
    ax.annotate("Input pin (L, W)",xy=(102,38),xytext=(67,52),fontsize=8,color=orange,
                arrowprops=dict(arrowstyle="-",color=orange))
    ax.annotate("X carriage",xy=(27,-19),xytext=(-12,-32),fontsize=8,color=blue,
                arrowprops=dict(arrowstyle="-",color=blue))
    ax.annotate("",xy=(100,-38),xytext=(0,-38),arrowprops=dict(arrowstyle="<->",color=dark))
    ax.text(50,-37,"L = 100 mm",ha="center",va="bottom",fontsize=8)
    ax.set(xlim=(-53,120),ylim=(-43,60),aspect="equal",title="Plan view · two free input axes")
    def spring(a,b,x):
        y=np.linspace(a,b,90); phase=np.linspace(0,10*np.pi,90)
        dx=2*np.sin(phase);dx[:5]=dx[-5:]=0
        bx.plot(x+dx,y,color=orange,lw=1.5)
    # Relative y-axis on mobile carriage. Opposed springs attach to the same follower
    # by a lightweight yoke offset in height from the guide, never through the beam.
    bx.add_patch(patches.Rectangle((0,-21),23,51,fc="#edf4f6",ec=blue,lw=1.4))
    for yy in (-17,26):
        rail(bx,(4,yy),(19,yy),dark,2)
    for xx in (3,19):rail(bx,(xx,-17),(xx,26),blue,1)
    bx.add_patch(patches.Rectangle((2.5,2),17,5,ec=dark,fc="white",lw=1.2))
    spring(-17,2,11);spring(7,26,11)
    bx.annotate("Two 60 N/m springs\npreloaded in opposition",xy=(11,17),xytext=(25,21),fontsize=8,
                arrowprops=dict(arrowstyle="-",color=gray))
    bx.annotate("Moving yoke\nconstrained by guide pin",xy=(12,4),xytext=(25,3),fontsize=8,
                arrowprops=dict(arrowstyle="-",color=gray))
    bx.annotate("Both anchors travel\nwith the X carriage",xy=(16,-17),xytext=(25,-12),fontsize=8,
                arrowprops=dict(arrowstyle="-",color=gray))
    bx.set(xlim=(-5,68),ylim=(-28,32),aspect="equal",title="Output spring on the X carriage")
    for axis in (ax,bx):axis.axis("off")
    fig.savefig(out/"passive_multiplier.png",dpi=220,bbox_inches="tight");plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    dimensioning(a.out);schematic(a.out)
