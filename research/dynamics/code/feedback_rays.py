"""Trace continuum characteristics through the finite-resolution reconstructed metrics.

Run with the same dependencies as feedback_response.py. The inputs are regenerated
with that script's Cartesian lattice solver; rays are eikonal test signals.
"""
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from feedback_response import (CSTAR, DATA, FIGURES, LENGTH, LAMBDA, RADIUS,
                               BUMP_RADIUS, PHASE_AMPLITUDE, initial_state, trajectory)


def gradient(field, spacing, axis):
    return (np.roll(field,2,axis=axis)-8*np.roll(field,1,axis=axis)
            +8*np.roll(field,-1,axis=axis)-np.roll(field,-2,axis=axis))/(12*spacing)


def interpolate(field, position, spacing):
    n=field.shape[0]
    x,y=position/spacing
    i,j=int(np.floor(x)),int(np.floor(y))
    x,y=x-i,y-j
    return ((1-x)*(1-y)*field[i%n,j%n]+x*(1-y)*field[(i+1)%n,j%n]
            +(1-x)*y*field[i%n,(j+1)%n]+x*y*field[(i+1)%n,(j+1)%n])


def ray_slope(state, maps, spacing):
    position=state[:2]
    angle=state[2]
    speed,cx,cy=[interpolate(m,position,spacing) for m in maps]
    dx,dy=np.cos(angle),np.sin(angle)
    return np.array([speed*dx,speed*dy,dy*cx-dx*cy])


def trace(speed, spacing, times, origin):
    # The ray solve uses the reconstructed speed and its fourth-order spatial gradient.
    cx,cy=gradient(speed,spacing,-2),gradient(speed,spacing,-1)
    state=np.array([*origin,0.])
    rows=[state.copy()]
    for i,dt in enumerate(np.diff(times)):
        before=speed[i],cx[i],cy[i]
        after=speed[i+1],cx[i+1],cy[i+1]
        mid=tuple((a+b)/2 for a,b in zip(before,after))
        k1=ray_slope(state,before,spacing)
        k2=ray_slope(state+k1*dt/2,mid,spacing)
        k3=ray_slope(state+k2*dt/2,mid,spacing)
        k4=ray_slope(state+k3*dt,after,spacing)
        state=state+(k1+2*k2+2*k3+k4)*dt/6
        rows.append(state.copy())
    return np.asarray(rows)


def calculate(n,dt,save_every=1):
    spacing=LENGTH/n
    origin=np.array([3.,6.+1/3])
    grid,_,_,source,_=initial_state(n)
    times,c,_,_=trajectory(n,.3,dt,save_every)
    tracks=np.array([trace(np.sqrt(c[:,j]),spacing,times,origin) for j in (1,2)])
    cubic=np.array([-interpolate(gradient(s,spacing,1),origin,spacing)/(12*np.sqrt(CSTAR))
                    for s in source])
    return times,tracks,cubic


def main():
    DATA.mkdir(parents=True,exist_ok=True)
    FIGURES.mkdir(parents=True,exist_ok=True)
    n=72
    times,tracks,cubic=calculate(n,.000625)
    coarse_times,coarse,_=calculate(n,.00125)
    assert np.allclose(coarse_times,times[::2])
    results={}
    for i,name in enumerate(("velocity","phase")):
        sel=np.argmin(np.abs(times-.01))
        results[name]=dict(analytic_cubic_coefficient=float(cubic[i]),
             measured_angle_over_t3_at_t001=float(tracks[i,sel,2]/times[sel]**3),
             angle_at_t01_rad=float(tracks[i,np.argmin(abs(times-.1)),2]),
             angle_at_t03_rad=float(tracks[i,-1,2]),
             transverse_displacement_at_t03=float(tracks[i,-1,1]-tracks[i,0,1]),
             max_abs_angle_change_on_halving=float(np.max(abs(tracks[i,::2,2]-coarse[i,:,2]))))
    assert results['velocity']['angle_at_t01_rad']*results['phase']['angle_at_t01_rad']<0
    assert max(abs(q['measured_angle_over_t3_at_t001']/q['analytic_cubic_coefficient']-1) for q in results.values())<.06
    dy=1/3
    bump=1-dy**2/BUMP_RADIUS**2
    dtheta=-12*PHASE_AMPLITUDE*dy*bump**5/BUMP_RADIUS**2
    ddtheta=-12*PHASE_AMPLITUDE*(bump**5-10*dy**2*bump**4/BUMP_RADIUS**2)/BUMP_RADIUS**2
    c3=-2*LAMBDA*RADIUS**2*CSTAR*(2*dtheta*ddtheta)/(12*np.sqrt(CSTAR))
    cubic_cont=[float(c3),float(-c3*(1+LAMBDA*RADIUS**2/CSTAR))]
    space=[]
    for nn in (36,72,144):
        # Fix both evolution step and ray sampling interval across resolutions.
        ts,tr,cb=calculate(nn,.000625,4)
        k=np.argmin(abs(ts-.10))
        space.append(dict(n=nn, a=LENGTH/nn, cubic=cb.tolist(),
                          angles_t01=tr[:,k,2].tolist(), offsets_t03=(tr[:,-1,1]-tr[:,0,1]).tolist()))
    info=dict(n=n,spacing=LENGTH/n,step=.000625,emitter=[3.,6.+1/3],
              initial_direction=[1.,0.],units="dimensionless, angles in radians",
              interpretation="Characteristics reconstructed from the nonlinear lattice fields. Finite-wavelength probe propagation is a separate observable.",
              continuum_launch_cubic_coefficients=cubic_cont, spatial_refinement=space,
              results=results)
    (DATA/'feedback_rays.json').write_text(json.dumps(info,indent=2)+'\n')
    with (DATA/'feedback_rays.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t','x_velocity','y_velocity','angle_velocity','x_phase','y_phase','angle_phase'])
        w.writerows(np.column_stack((times,tracks[0],tracks[1])))
    fig,axes=plt.subplots(1,2,figsize=(8.0,2.8),layout="constrained")
    for j,(name,color) in enumerate((('Velocity','#106d99'),('Phase gradient','#bd583a'))):
        axes[0].plot(times,tracks[j,:,2],color=color,lw=2,label=name)
        sel=times<=.09
        axes[0].plot(times[sel],cubic[j]*times[sel]**3,color=color,ls=':',lw=1.8)
        axes[1].plot(tracks[j,:,0],tracks[j,:,1]-tracks[j,0,1],color=color,lw=2,label=name)
    for ax in axes:ax.grid(alpha=.15);ax.axhline(0,color=".5",lw=.8)
    axes[0].set(xlabel="Time",ylabel="Ray angle (rad)")
    axes[0].set_title("A    Initial bending",fontsize=10,loc="left")
    axes[0].legend(frameon=False,fontsize=8)
    axes[1].set(xlabel="Longitudinal position x",ylabel="Transverse offset Δy")
    axes[1].set_title("B    Separation from the unloaded ray",fontsize=10,loc="left")
    fig.savefig(FIGURES/'feedback_rays.png',dpi=220)
    plt.close(fig)
    print(json.dumps(info,indent=2))


if __name__=="__main__":
    main()
