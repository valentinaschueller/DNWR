#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Mar  9 16:12:13 2020

@author: Peter Meisrimel, Lund University
"""
import matplotlib.pyplot as plt
import numpy as np

#############################################################
#  DNWR IMPLICIT EULER, Multirate
#############################################################
def solve_dirichlet_IE(self, t, dt, uold, ug_WF_f): 
    ug_old, ug_new = ug_WF_f(t), ug_WF_f(t + dt)
    ug_dot_new = (ug_new - ug_old)/dt
    unew = self.linear_solver(self.M1 + dt*self.A1,
                              self.M1.dot(uold) - dt*(self.M1g.dot(ug_dot_new) + self.A1g.dot(ug_new)))
    flux = self.Mg1.dot((unew - uold)/dt) + self.Ag1.dot(unew) + self.Mgg1.dot(ug_dot_new) + self.Agg1.dot(ug_new)
    return unew, flux

def solve_neumann_IE(self, t, dt, uold, ug_old, flux):
    n = len(ug_old)
        
    b = self.Neumann_M.dot(np.hstack((uold, ug_old)))
    b[-n:] -= dt*flux(t + dt)
    unew = self.linear_solver(self.Neumann_M + dt*self.Neumann_A, b)
    return unew[:-n], unew[-n:]

def DNWR_IE(self, tf, N1, N2, init_cond, theta = None, maxiter = 100, TOL = 1e-8, interp_kind="linear"):
    if self.WR_type != 'DNWR': raise ValueError('invalid solution method')
    dt1, dt2 = tf/N1, tf/N2
    ## get theta_opt if no theta is given
    if theta is None: theta = self.DNWR_theta_opt(dt1, dt2)
    
    u10, u20, ug0 = self.get_initial_values(init_cond) ## different for 1D and 2D
    flux0 = np.zeros(ug0.shape) ## placeholder only, will be overwritten
    
    t1, t2 = np.linspace(0, tf, N1+1), np.linspace(0, tf, N2+1) # time grids
    ug_WF_old = [np.copy(ug0) for i in range(N2 + 1)] # waveform of ug, N grid
    ug_WF_new = [np.copy(ug0) for i in range(N2 + 1)] # waveform of ug, N grid
    flux_WF = [np.copy(flux0) for i in range(N1 + 1)] # waveform of fluxes, D grid
   
    rel_tol_fac, updates = self.norm_interface(ug0), []
    if rel_tol_fac < 1e-6: rel_tol_fac = 1. ## safeguard again too small update factor
    for k in range(maxiter):
        # Dirichlet time-integration
        u1 = np.copy(u10)
        ug_WF_func = self.interpolation(t2, ug_WF_old, kind=interp_kind)
        for i, t in enumerate(t1[:-1]):
            u1, flux_WF[i+1] = self.solve_dirichlet_IE(t, dt1, u1, ug_WF_func)
            if i == 0: ## compute initial flux
                u1dot = (-u10 + u1)/dt1
                ugdot = (-ug0 + ug_WF_func(dt1))/dt1
                flux_WF[0] = self.Mgg1.dot(ugdot) + self.Mg1.dot(u1dot) + self.Agg1.dot(ug0) + self.Ag1.dot(u10)
            
        # Neumann time-integration
        u2 = np.copy(u20)
        flux_WF_func = self.interpolation(t1, flux_WF, kind=interp_kind)
        for i, t in enumerate(t2[:-1]):
            u2, ug_WF_new[i+1] = self.solve_neumann_IE(t, dt2, u2, ug_WF_new[i], flux_WF_func)
            
        # relaxation
        tmp = np.copy(ug_WF_old[-1]) # backup of old last value
        # new becomes old in next iteration
        ug_WF_old = [theta*ug_WF_new[i] + (1-theta)*ug_WF_old[i] for i in range(len(t2))]
            
        # bookkeeping
        updates.append(self.norm_interface(ug_WF_old[-1] - tmp))
        if updates[-1]/rel_tol_fac < TOL: # STOPPING CRITERIA FOR FIXED POINT ITERATION
            break
    return u1, u2, ug_WF_old[-1], updates, k + 1

def compare_averaging(init_cond, tf = 3600, theta = 1, WR_type = 'DNWR', order = 1, TOL = 1e-13, **kwargs):        
    prob = get_problem(WR_type = WR_type, **kwargs)
    solver = get_solver(prob, order, WR_type)
    
    u1_ref, u2_ref, ug_ref, _, prob_mono = solve_monolithic(tf, 60, init_cond, order, **kwargs)

    fig_res, ax_res = plt.subplots()
    fig_cr, ax_cr = plt.subplots()

    u1, u2, ug, updates, it = solver(tf, 1, 1, init_cond, theta, TOL = TOL, interp_kind="linear")
    error = prob_mono.norm_inner(u1_ref - u1, u2_ref - u2, ug_ref - ug)
    ax_res.semilogy(np.arange(1, it+1), updates, color="k", label=r"one step, $\mathcal{T}=1\,h$", ls="-", marker="1")
    print(rf"Error one step, T=1h: {error}")

    updates = np.array(updates)
    cr = updates[1:] / updates[:-1]
    ax_cr.plot(np.arange(1, it), cr, color="k", label=r"one step, $\mathcal{T}=1\,h$", ls="-", marker="1")

    u1, u2, ug, updates, it = solver(tf / 60, 1, 1, init_cond, theta, TOL = TOL, interp_kind="linear")
    ax_res.semilogy(np.arange(1, it+1), updates, color="k", label=r"one step, $\mathcal{T}=60\,s$", ls="--", marker="+")

    updates = np.array(updates)
    cr = updates[1:] / updates[:-1]
    ax_cr.plot(np.arange(1, it), cr, color="k", label=r"one step, $\mathcal{T}=60\,s$", ls="--", marker="+")

    u1, u2, ug, updates, it = solver(tf, 60, 6, init_cond, theta, TOL = TOL, interp_kind="linear")
    error = prob_mono.norm_inner(u1_ref - u1, u2_ref - u2, ug_ref - ug)
    ax_res.semilogy(np.arange(1, it+1), updates, color="C9", label=r"$\mathcal{T}=1\,h$, MR + lin.", ls="-.", marker="x")
    print(rf"Error T=1h, MR + lin.: {error}")

    updates = np.array(updates)
    cr = updates[1:] / updates[:-1]
    ax_cr.plot(np.arange(1, it), cr, color="C9", label=r"$\mathcal{T}=1\,h$, MR + lin.", ls="-.", marker="x")

    u1, u2, ug, updates, it = solver(tf, 60, 6, init_cond, theta, TOL = TOL, interp_kind="average")
    error = prob_mono.norm_inner(u1_ref - u1, u2_ref - u2, ug_ref - ug)
    ax_res.semilogy(np.arange(1, it+1), updates, color="C8", label=r"$\mathcal{T}=1\,h$, MR + avg.", ls=":", marker=".")
    print(rf"Error T=1h, MR + avg.: {error}")

    updates = np.array(updates)
    cr = updates[1:] / updates[:-1]
    ax_cr.plot(np.arange(1, it), cr, color="C8", label=r"$\mathcal{T}=1\,h$, MR + avg.", ls=":", marker=".")

    ax_cr.hlines(prob.theoretical_conv_rate(tf, theta), 1, it-1, color="C7", label="Theory", ls="-")
    

    ax_res.set(xlabel="Iteration", ylabel="Residual Norm")
    ax_res.legend()
    ax_res.grid()

    ax_cr.set(xlabel="Iteration", ylabel="Convergence Rate")
    ax_cr.legend()
    ax_cr.grid()

    return fig_res, fig_cr
        

if __name__ == '__main__':
    from FSI_verification import get_problem, get_solver, solve_monolithic
    from FSI_verification import get_parameters, get_init_cond

    plt.style.use('article.mplstyle')
    
    for which in ['air_water', 'air_ice', 'air_snow']:
        pp = get_parameters(which)
        init_cond_1d = get_init_cond(1, True)
        p1 = {'len_1' : 50, 'len_2': 50, 'init_cond': init_cond_1d, 'n': 50, 'dim': 1, 'order': 1, 'WR_type': 'DNWR', **pp}
        fig_res, fig_cr = compare_averaging(**p1)
        fig_res.savefig(f"{which}_time_averaging_comparison.png", dpi=200, bbox_inches="tight")
        fig_cr.savefig(f"{which}_conv_rate_averaging.png", dpi=200, bbox_inches="tight")
