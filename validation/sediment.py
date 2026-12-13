#!/usr/bin/env python3
"""Sediment transport and bed change: tests with known answers.

settle   Uniform suspension settling in still water: the clear-water front
         falls at w_s and the bed rises by C0 H/(1 - p).
entrain  Clear water flows onto a loose bed (uniform velocity, constant
         diffusivity): the concentration field against a fine-grid march
         of the same advection-settling-diffusion problem, and the far
         field against C = (E/w_s) exp(-w_s z/eps).
hump     Bedload q_b = A u^3 (Grass) moves a hump: the bed against the
         simple-wave solution z_b(x - c(z_b) t) with the steady flow of
         Bernoulli's equation.

usage: sediment.py build <dir> [names]
       sediment.py check <dir> [out.png]
"""
import os, sys, math, re, subprocess
import numpy as np
import make_case as mc
from stratified import edit


def read_field(case, time, name, n):
    """Internal values of a scalar field (uniform or a list)."""
    txt = open(os.path.join(case, time, name)).read()
    i = txt.index("internalField")
    head = txt[i:txt.index("\n", i)]
    if "nonuniform" not in head:
        return np.full(n, float(head.split()[-1].rstrip(";")))
    j = txt.index("(", i)
    v = np.array(txt[j + 1:txt.index(")", j)].split(), float)
    assert len(v) == n, (name, len(v), n)
    return v


def series(case, n, name):
    ds = sorted((d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+-]+", d) and d != "0"
                 and os.path.exists(os.path.join(case, d, name))), key=float)
    return np.array([float(d) for d in ds]), [read_field(case, d, name, n) for d in ds]
from wave_current import cur_bc

G = 9.81
KAPPA = 0.41
SOLVER = """
    "(C|CFinal)"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-14;
        relTol          0;
    }
"""


def schemes(case, scheme="Gauss limitedLinear 1"):
    edit(case, "system/fvSchemes", "    div((nuEff*dev2(T(grad(U))))) Gauss linear;",
         f"    div((nuEff*dev2(T(grad(U))))) Gauss linear;\n    div(phiC,C)     {scheme};")


def sed_dict(**kw):
    body = "\n".join(f"    {k:<16s} {v};" for k, v in kw.items())
    return f"\nsediment\n{{\n{body}\n}}\n"


def wave_friction_factor(Uw, T, ks, nu=1e-6, fmax=0.3):
    """Wave friction factor of Soulsby (1997) and Soulsby & Clarke (2005)
    for the amplitude Uw of the near-bed velocity and the period T: the
    larger of the rough one 1.39 (A/z0)^-0.52 (z0 = ks/30) and the smooth
    one (2 Re^-0.5 up to Re = Uw A/nu = 1.5e5, 0.0521 Re^-0.187 above), at
    most fmax; 0 without waves.  As sedWaveFw of createSediment.H."""
    if Uw <= 1e-15:
        return 0.0
    A = Uw * T / (2 * math.pi)
    Re = Uw * A / nu
    smooth = 2 / math.sqrt(Re) if Re <= 1.5e5 else 0.0521 * Re ** -0.187
    return min(max(1.39 * (30 * A / ks) ** -0.52, smooth), fmax)


def wave_skin_friction(t, u, z1, T, ks, nu=1e-6, periods=5.0, fmax=0.3, guard=0.5,
                       full=False):
    """The skin friction over the density of skinFriction wave [m2/s2; n x 2]
    for a record u of the velocity of the bottom cell (n, or n x 2) at the
    times t, step by step as sediment.H has it.  z1: the centre of the
    bottom cell above the bed (a number or n values).

    The running mean <u> and the amplitude U_w = sqrt(2) rms(u - <u>) weigh
    each step with dt/min(time so far, periods T), and U_w is not below
    guard |u - <u>|.  The log law is taken at the edge of the wave
    boundary layer, the level where it has the wave friction factor f_w(U_w),
    L_d = min(L_1, kappa sqrt(2/f_w)) with L_1 = ln(30 z1/ks) of the cell
    centre, for the velocity there, u_d = <u> L_d/L_1 + (u - <u>):
    tau/rho = (kappa/L_d)^2 |u_d| u_d.
    full: also U_w, f_w, L_d/L_1 and |<u>| of each step."""
    t = np.asarray(t, float)
    u = np.asarray(u, float).reshape(len(t), -1)
    if u.shape[1] == 1:
        u = np.column_stack([u[:, 0], np.zeros(len(t))])
    z1 = np.broadcast_to(np.asarray(z1, float), (len(t),))
    um, var, tw = np.zeros(2), 0.0, 0.0
    tau, more = np.zeros((len(t), 2)), np.zeros((len(t), 4))
    for n in range(len(t)):
        dt = t[n] - t[n - 1] if n else t[0]
        w = dt / min(tw + dt, periods * T)
        um += w * (u[n] - um)
        ut = u[n] - um
        var += w * (ut @ ut - var)
        Uw = max(math.sqrt(2 * max(var, 0.0)), guard * math.hypot(*ut))
        L1 = max(math.log(30 * z1[n] / ks), 1.0)
        fw = wave_friction_factor(Uw, T, ks, nu, fmax)
        Ld = min(L1, KAPPA * math.sqrt(2 / fw)) if fw > 0 else L1
        ud = um * Ld / L1 + ut
        tau[n] = (KAPPA / Ld) ** 2 * math.hypot(*ud) * ud
        more[n] = Uw, fw, Ld / L1, math.hypot(*um)
        tw += dt
    return (tau, more) if full else tau


def running_amplitude(t, u, T, periods=5.0):
    """Running mean and amplitude sqrt(2) rms of a record u (n, or n x 2)
    of the velocity of the bottom cell, as sediment.H keeps them: each step
    with the weight dt/min(time so far, periods T)."""
    t = np.asarray(t, float)
    u = np.asarray(u, float).reshape(len(t), -1)
    um, var, tw = np.zeros(u.shape[1]), 0.0, 0.0
    mean, amp = np.zeros_like(u), np.zeros(len(t))
    for n in range(len(t)):
        dt = t[n] - t[n - 1] if n else t[0]
        w = dt / min(tw + dt, periods * T)
        um += w * (u[n] - um)
        ut = u[n] - um
        var += w * (ut @ ut - var)
        mean[n], amp[n] = um, math.sqrt(2 * max(var, 0.0))
        tw += dt
    return mean, amp


def mean_reference_stress(t, u, z1, T, ks, kw, eff, amp=1.0, sgd=None, thcr=None,
                          periods=5.0, fmax=0.3):
    """T^1.5 of the time-averaged effective stress of referenceStress
    timeAveraged, step by step as sediment.H has it, for a record u (n, or
    n x 2) of the velocity of the bottom cell at the times t: the log law
    of the running mean velocity at the cell centre z1 (a number or n
    values) with ks, plus eff f_w U_w^2/4 with U_w = amp sqrt(2) rms of the
    running values and f_w = exp(-6 + 5.2 (A_w/kw)^-0.19), A_w = U_w T/2 pi
    (the peak orbital excursion), at most fmax.  Returns T^1.5 and the
    stress over the density."""
    t = np.asarray(t, float)
    u = np.asarray(u, float).reshape(len(t), -1)
    z1 = np.broadcast_to(np.asarray(z1, float), (len(t),))
    um, Uw = running_amplitude(t, u, T, periods)
    L1 = np.maximum(np.log(30 * z1 / ks), 1.0)
    tau = (KAPPA * np.sqrt((um ** 2).sum(axis=1)) / L1) ** 2
    U = amp * Uw
    x = -6 + 5.2 * (np.maximum(U, 1e-300) * T / (2 * math.pi) / kw) ** -0.19
    fw = np.where(U > 1e-15, np.exp(np.minimum(x, math.log(fmax))), 0.0)
    tau = tau + eff * 0.25 * fw * U ** 2
    return np.maximum(tau / sgd / thcr - 1, 0.0) ** 1.5, tau


def wave_mixing(Uw, T, ws, D, ks, kw=None, coeff=0.018, layer=0.0, lmin=0.1, lmax=0.5,
                nu=1e-6, fmax=0.3):
    """Near-bed mixing coefficient of the waves and the thickness of its
    layer (waveMixing; van Rijn 2007): eps_w = coeff beta_w delta_s U_w up
    to delta_s = 2 delta_w, delta_w = 0.36 A (A/kw)^-0.25, within lmin and
    lmax (or layer itself) and half the depth D; beta_w = 1 + 2 (ws/u*_w)^2
    <= 1.5 with u*_w = sqrt(f_w/2) U_w.  As sediment.H."""
    if Uw <= 1e-15:
        return 0.0, 0.0
    A = Uw * T / (2 * math.pi)
    ds = layer if layer > 0 else min(max(0.72 * A * (A / (kw or ks)) ** -0.25, lmin), lmax)
    ds = min(ds, 0.5 * D)
    usw = math.sqrt(0.5 * wave_friction_factor(Uw, T, ks, nu, fmax)) * Uw
    return coeff * min(1 + 2 * (ws / max(usw, 1e-15)) ** 2, 1.5) * ds * Uw, ds


def profile_load(a, z1, zTop, D, K, eW, dS, ws, Dm, n=64):
    """Integral from a to zTop of the equilibrium profile phi(z) =
    exp(-int_a^z ws/eps dz'), eps = Dm + sqrt((K z (1 - z/D))^2 + eW^2)
    with eW up to dS, and phi(z1) (a <= z1 < zTop): the load of the bottom
    cell over the concentration at a, and the share of the level z1.
    As profileLoad of sediment.H (trapezoidal rule in ln z), which has
    Dm = 0: there K comes from the mixing coefficient of the bottom cell,
    its molecular part included."""
    zb = [a]
    if a < dS < z1:
        zb.append(dS)
    iz1 = len(zb)
    zb.append(z1)
    if z1 < dS < zTop:
        zb.append(dS)
    zb.append(zTop)
    I, p0, phi1 = 0.0, 1.0, 1.0
    for s in range(len(zb) - 1):
        wave = 0.5 * (zb[s] + zb[s + 1]) <= dS

        def gz(z):
            ec = K * z * max(1 - z / D, 0.0)
            return ws * z / max(Dm + (math.hypot(ec, eW) if wave else ec), 1e-300)

        du = math.log(zb[s + 1] / zb[s]) / n
        r = math.exp(du)
        z0, h0 = zb[s], gz(zb[s])
        for k in range(1, n + 1):
            z = zb[s + 1] if k == n else z0 * r
            h = gz(z)
            p = p0 * math.exp(-min(0.5 * (h0 + h) * du, 50.0))
            I += 0.5 * (p0 * z0 + p * z) * du
            z0, h0, p0 = z, h, p
        if s + 1 == iz1:
            phi1 = p0
    return I, phi1


def suspension_1dv(t, E, eW, dS, D, a, ws, Dm, K=0.0, n=300, zout=()):
    """Resolved reference of the suspension of one column: dc/dt =
    d/dz(eps dc/dz + ws c) between the pick-up level a and the height D,
    with eps = Dm + sqrt((K z (1 - z/D))^2 + eW^2) (eW up to dS), the
    pick-up E(t) and the deposition ws c(a) at a, on n cells that grow
    from a (exponential fitting, implicit).  E, eW, dS: numbers or one
    value per time.  Returns the load [m] at each time, and with zout the
    load below each of these heights as well."""
    from scipy.linalg import solve_banded
    t = np.asarray(t, float)
    nt = len(t)
    E, eW, dS = (np.broadcast_to(np.asarray(v, float), (nt,)) for v in (E, eW, dS))
    zf = np.geomspace(a, D, n + 1)
    dz = np.diff(zf)
    zc = 0.5 * (zf[1:] + zf[:-1])
    d = np.diff(zc)
    zi = zf[1:-1]
    ec = K * zi * np.maximum(1 - zi / D, 0.0)
    below = [zf[1:] <= z for z in zout]
    c = np.zeros(n)
    load = np.zeros(nt)
    part = np.zeros((nt, len(zout)))
    for it in range(nt):
        dt = t[it] - t[it - 1] if it else t[0]
        eps = Dm + np.where(zi <= dS[it], np.hypot(ec, eW[it]), ec)
        P = np.minimum(ws * d / eps, 500.0)
        em = np.exp(-P)
        # upward flux between the cells i and i+1: ws (c_i em - c_{i+1})/(1 - em)
        lo = np.where(P > 1e-8, ws * em / np.maximum(1 - em, 1e-300), eps / d)
        up = np.where(P > 1e-8, ws / np.maximum(1 - em, 1e-300), eps / d)
        # bed: net flux E e^-Ph - ws c_1 through the half cell below the first centre
        e1 = Dm + (math.hypot(K * zf[0], eW[it]) if zf[0] <= dS[it] else K * zf[0])
        eh = math.exp(-min(ws * 0.5 * dz[0] / e1, 500.0))
        ab = np.zeros((3, n))
        ab[1] = dz / dt
        ab[1, :-1] += lo
        ab[1, 1:] += up
        ab[0, 1:] = -up
        ab[2, :-1] = -lo
        ab[1, 0] += ws
        rhs = c * dz / dt
        rhs[0] += E[it] * eh
        c = solve_banded((1, 1), ab, rhs)
        load[it] = float(c @ dz)
        for k, m in enumerate(below):
            part[it, k] = float(c[m] @ dz[m])
    return (load, part) if len(zout) else load


def write_C(case, internal, patches, empty=True):
    bf = "".join(f"    {n}\n    {{\n        {t}\n    }}\n" for n, t in patches.items())
    if empty:
        bf += "    frontAndBack\n    {\n        type            empty;\n    }\n"
    mc.write(case, "0/C", "volScalarField", f"""
dimensions      [0 0 0 0 0 0 0];

internalField   {internal};

boundaryField
{{
{bf}}}
""")


ZG = "type            zeroGradient;"

# ------------------------------------------------------------------ settle
SETTLE = dict(L=0.2, H=0.5, Nx=4, Nz=50, C0=0.01, ws=0.01, por=0.4, dt=0.05, endTime=70.0)


def settle(case, p=SETTLE):
    mc.constant_files(case, nh_extra=sed_dict(d50=1e-4, settlingVelocity=p["ws"], porosity=p["por"],
                                              pickup="none", bedload="none", diffusivity=1e-9))
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(5 / p["dt"])),
                    extraSolver=SOLVER)
    schemes(case)
    mc.blockmesh_flat(case, p["L"], p["H"], p["L"] / p["Nx"], p["Nx"], p["Nz"])
    mc.common_fields(case)
    write_C(case, f"uniform {p['C0']:g}", dict(surface=ZG, bottom=ZG, left=ZG, right=ZG))
    mc.allrun(case, "runApplication blockMesh\nrunApplication NHFOAM\n")


def settle_check(case, p=SETTLE):
    n = p["Nx"] * p["Nz"]
    t, F = series(case, n, "C")
    _, B = series(case, n, "bedChange")
    out = []
    for ti, f, b in zip(t, F, B):
        prof = f.reshape(p["Nz"], p["Nx"]).mean(axis=1)                 # bottom to top
        rise = b.mean()
        H = p["H"] - rise
        susp = prof.mean() * H
        front = susp / p["C0"]                                           # height of the suspension
        out.append((ti, rise, front, susp + (1 - p["por"]) * rise))
    return np.array(out)


# ----------------------------------------------------------------- entrain
ENT = dict(L=30.0, h=0.4, U=0.5, dx=0.1, Nz=20, d50=2e-4, ws=0.02, eps=4e-3, x0=5.0, dt=0.02,
           endTime=150.0, ramp=10.0)


def entrain_pickup(p=ENT, Nz=None):
    """Pick-up E [m/s] of van Rijn (1984) as the solver evaluates it."""
    Nz = Nz or p["Nz"]
    s, nu = 2.65, 1e-6
    sgd = (s - 1) * G * p["d50"]
    Ds = p["d50"] * ((s - 1) * G / nu ** 2) ** (1 / 3)
    thcr = 0.30 / (1 + 1.2 * Ds) + 0.055 * (1 - math.exp(-0.020 * Ds))
    z1 = 0.5 * p["h"] / Nz
    us = KAPPA * p["U"] / math.log(30 * z1 / (2.5 * p["d50"]))
    T = max(us ** 2 / sgd / thcr - 1, 0)
    return 0.00033 * math.sqrt(sgd) * Ds ** 0.3 * T ** 1.5, us, thcr


def entrain(case, p=ENT, Nz=None):
    Nz = Nz or p["Nz"]
    L, h, dx = p["L"], p["h"], p["dx"]
    mc.constant_files(case, nh_extra=sed_dict(d50=p["d50"], settlingVelocity=p["ws"], pickup="vanRijn",
                                              bedload="none", bedChange="no", diffusivity=p["eps"],
                                              erodibleRange=f"({p['x0']:g} 1e9)", thickness=1.0))
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(p["endTime"] / p["dt"])),
                    libs=True, extraSolver=SOLVER)
    schemes(case)
    mc.blockmesh_flat(case, L, h, dx, int(round(L / dx)), Nz)
    mc.common_fields(case)
    mc.set_patch(case, "U", "left", cur_bc("left", h, p["U"], p["ramp"]))
    mc.set_patch(case, "U", "right", cur_bc("right", h, p["U"], p["ramp"]))
    write_C(case, "uniform 0", dict(surface=ZG, bottom=ZG, left="type            fixedValue;\n        value           uniform 0;",
                                    right=ZG))
    mc.allrun(case, "runApplication blockMesh\nrunApplication NHFOAM\n")


def entrain_reference(p=ENT, n=400, xs=(), Nz=None):
    """March U dC/dx = d/dz(eps dC/dz + w_s C) from x0 with the flux E at
    the bed and no flux at the surface (implicit, n cells)."""
    E = entrain_pickup(p, Nz)[0]
    h, U, ws, eps = p["h"], p["U"], p["ws"], p["eps"]
    dz = h / n
    z = (np.arange(n) + 0.5) * dz
    dx = 0.005
    A = np.zeros((n, n))
    for i in range(n):
        # fluxes (upward positive) at the faces: F = -eps dC/dz - ws C(upper cell)
        if i < n - 1:                                   # top face of cell i
            A[i, i] += eps / dz ** 2
            A[i, i + 1] += -eps / dz ** 2 - ws / dz
        if i > 0:                                       # bottom face of cell i
            A[i, i] += eps / dz ** 2 + ws / dz
            A[i, i - 1] += -eps / dz ** 2
        else:
            A[i, i] += ws / dz                          # deposition w_s C_1
    M = np.eye(n) * U / dx + A
    Minv = np.linalg.inv(M)
    b = np.zeros(n)
    b[0] = E / dz
    C = np.zeros(n)
    out = {}
    x = p["x0"]
    todo = sorted(xs)
    while todo:
        C = Minv @ (U / dx * C + b)
        x += dx
        if x >= todo[0] - 1e-9:
            out[todo.pop(0)] = C.copy()
    return z, out, E


def entrain_check(case, p=ENT, Nz=None):
    Nz = Nz or p["Nz"]
    Nx = int(round(p["L"] / p["dx"]))
    t, F = series(case, Nx * Nz, "C")
    C = F[-1].reshape(Nz, Nx)
    x = (np.arange(Nx) + 0.5) * p["dx"]
    z = (np.arange(Nz) + 0.5) * p["h"] / Nz
    xs = [6.0, 8.0, 12.0, 20.0, 28.0]
    idx = [int(np.argmin(abs(x - v))) for v in xs]
    zr, ref, E = entrain_reference(p, xs=[x[i] for i in idx], Nz=Nz)
    rows = []
    for i in idx:
        r = ref[x[i]]
        ri = np.interp(z, zr, r)
        load = C[:, i].mean() * p["h"]
        rows.append(dict(x=x[i], prof=C[:, i], ref=r, load=load, load_ref=r.mean() * p["h"],
                         rms=float(np.sqrt(np.mean((C[:, i] - ri) ** 2)) / ri.max())))
    eq = E / p["ws"] * np.exp(-p["ws"] * zr / p["eps"])
    return dict(z=z, zr=zr, rows=rows, E=E, eq=eq, load_eq=eq.mean() * p["h"])


# -------------------------------------------------------------------- hump
HUMP = dict(L=16.0, h=0.5, U=0.5, dx=0.05, Nz=5, a=0.05, x0=5.0, sig=0.8, A=1e-3, por=0.4, morFac=20.0,
            morStart=60.0, dt=0.02, endTime=180.0, ramp=20.0)


def hump_bed(x, p=HUMP):
    return p["a"] * np.exp(-((x - p["x0"]) ** 2) / (2 * p["sig"] ** 2))


def hump(case, p=HUMP):
    L, h, dx = p["L"], p["h"], p["dx"]
    Nx = int(round(L / dx))
    mc.constant_files(case, nh_extra=sed_dict(d50=2e-4, suspended="no", bedload="grass", A=p["A"], m=3,
                                              slopeFactor=0, porosity=p["por"], morFac=p["morFac"],
                                              morStart=p["morStart"]))
    mc.system_files(case, endTime=p["endTime"], deltaT=p["dt"], writeInterval=int(round(20 / p["dt"])), libs=True)
    xs = np.linspace(0, L, Nx + 1)
    mc.blockmesh_profile(case, list(xs), list(h - hump_bed(xs, p)), dx, dx, p["Nz"])
    mc.common_fields(case)
    mc.set_patch(case, "U", "left", cur_bc("left", h, p["U"], p["ramp"]))
    mc.set_patch(case, "U", "right", cur_bc("right", h, p["U"], p["ramp"]))
    mc.allrun(case, "runApplication blockMesh\nrunApplication NHFOAM\n")


def hump_reference(t, p=HUMP, n=4001):
    """Simple wave: each bed level travels at c(z_b) = (dq_b/dz_b)/(1 - p)
    with u(z_b) of the steady flow (discharge and Bernoulli head of the
    undisturbed channel).  Returns the characteristics (x, z_b)."""
    q, H0 = p["U"] * p["h"], p["U"] ** 2 / (2 * G)

    def u_of(zb):
        D = p["h"] - zb                                 # subcritical root of u^2/2g + (zb + D - h) = H0
        for _ in range(60):
            f = q * q / (2 * G * D * D) + zb + D - p["h"] - H0
            df = -q * q / (G * D ** 3) + 1
            D -= f / df
        return q / D

    xi = np.linspace(0, p["L"], n)
    zb = hump_bed(xi, p)
    dz = 1e-6
    c = np.array([(p["A"] * u_of(z + dz) ** 3 - p["A"] * u_of(z - dz) ** 3) / (2 * dz) for z in zb]) / (1 - p["por"])
    return xi + c * t, zb


def hump_check(case, p=HUMP):
    Nx = int(round(p["L"] / p["dx"]))
    t, B = series(case, Nx * p["Nz"], "bedChange")
    x = (np.arange(Nx) + 0.5) * p["dx"]
    # multi-block mesh: one block per column, cells ordered block by block (layers within)
    out = []
    for ti, b in zip(t, B):
        zb = hump_bed(x, p) + b.reshape(Nx, p["Nz"])[:, 0]
        tm = max(ti - p["morStart"], 0.0) * p["morFac"]
        xr, zr = hump_reference(tm, p)
        ok = np.all(np.diff(xr) > 0)
        zi = np.interp(x, xr, zr) if ok else np.full(Nx, np.nan)
        out.append(dict(t=ti, tm=tm, x=x, zb=zb, ref=zi, crest=x[np.argmax(zb)], crest_ref=xr[np.argmax(zr)],
                        zmax=zb.max(), vol=zb.sum() * p["dx"], rms=float(np.sqrt(np.nanmean((zb - zi) ** 2)))))
    return out


def plot(root, out):
    from latex_style import use_latex, save
    use_latex()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.8))
    p = SETTLE
    r = settle_check(os.path.join(root, "settle"))
    tt = np.linspace(0, p["endTime"], 200)
    rate = p["ws"] * p["C0"] / (1 - p["por"] - p["C0"])
    ax[0].plot(tt, np.minimum(rate * tt, p["C0"] * p["H"] / (1 - p["por"])) * 1e3, "k-", lw=1, label="kinematic theory")
    ax[0].plot(r[:, 0], r[:, 1] * 1e3, "o", color="C3", mfc="none", label="NHFOAM")
    ax[0].set_xlabel("time [s]"); ax[0].set_ylabel("bed rise [mm]"); ax[0].legend(fontsize=9, loc="lower right")
    e = entrain_check(os.path.join(root, "entrain40"), Nz=40)
    for k, row in enumerate(e["rows"]):
        ax[1].plot(row["ref"] * 1e3, e["zr"], "-", color=f"C{k}", lw=1)
        ax[1].plot(row["prof"] * 1e3, e["z"], ".", color=f"C{k}", ms=4, label=f"$x - x_0 = {row['x'] - ENT['x0']:.0f}$ m")
    ax[1].plot(e["eq"] * 1e3, e["zr"], "k--", lw=1, label="equilibrium")
    ax[1].set_xlabel(r"concentration [$10^{-3}$]"); ax[1].set_ylabel("height above the bed [m]"); ax[1].legend(fontsize=8)
    h = hump_check(os.path.join(root, "hump"))
    for k, o in enumerate([h[2], h[3], h[4], h[5]]):
        ax[2].plot(o["x"], o["ref"] * 1e3, "k-", lw=0.8, label="simple wave" if k == 0 else None)
        ax[2].plot(o["x"][::2], o["zb"][::2] * 1e3, ".", color=f"C{k}", ms=3, label=f"{o['tm']:.0f} s")
    ax[2].set_xlim(2.5, 10); ax[2].set_xlabel("$x$ [m]"); ax[2].set_ylabel("bed level [mm]"); ax[2].legend(fontsize=8, ncol=2)
    for a_, l in zip(ax, "abc"):
        a_.set_title(f"({l})", loc="left")
    fig.tight_layout()
    save(fig, out)


CASES = dict(settle=settle, entrain=entrain, entrain40=lambda c: entrain(c, Nz=40), hump=hump)

if __name__ == "__main__":
    cmd, root = sys.argv[1], sys.argv[2]
    if cmd == "build":
        for n in sys.argv[3:] or list(CASES):
            c = os.path.join(root, n)
            CASES[n](c)
            for f in ("log.NHFOAM", "log.blockMesh"):
                if os.path.exists(os.path.join(c, f)):
                    os.remove(os.path.join(c, f))
            subprocess.run([os.path.join(c, "Allrun")], check=True)
    elif cmd == "check":
        c = os.path.join(root, "settle")
        if os.path.exists(os.path.join(c, "log.NHFOAM")):
            r = settle_check(c)
            p = SETTLE
            print("settle: t, bed rise [mm] (theory w_s C0 t/(1 - p - C0)), total solids/initial")
            rate = p["ws"] * p["C0"] / (1 - p["por"] - p["C0"])
            for ti, rise, front, tot in r[::2]:
                print(f"  {ti:5.1f} {rise*1e3:7.3f} ({min(rate*ti, p['C0']*p['H']/(1-p['por']))*1e3:7.3f})  {tot/(p['C0']*p['H']):.6f}")
        for n, nz in (("entrain", 20), ("entrain40", 40)):
            c = os.path.join(root, n)
            if os.path.exists(os.path.join(c, "log.NHFOAM")):
                r = entrain_check(c, Nz=nz)
                print(f"{n}: E {r['E']:.4e} m/s, equilibrium load {r['load_eq']:.4e} m")
                for row in r["rows"]:
                    print(f"  x {row['x']:5.2f}  load {row['load']:.4e} (march {row['load_ref']:.4e}, {row['load']/row['load_ref']-1:+.2%})  profile rms/max {row['rms']:.3%}  C1 {row['prof'][0]:.4e} ({np.interp(r['z'][0], r['zr'], row['ref']):.4e})")
        c = os.path.join(root, "hump")
        if os.path.exists(os.path.join(c, "log.NHFOAM")):
            for o in hump_check(c):
                print(f"hump t {o['t']:6.1f} (bed time {o['tm']:7.0f} s) crest {o['crest']:.3f} ({o['crest_ref']:.3f}) height {o['zmax']*1e3:.2f} mm volume {o['vol']*1e3:.4f} rms {o['rms']*1e3:.3f} mm")
        if len(sys.argv) > 3:
            plot(root, sys.argv[3])
