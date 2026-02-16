
import matplotlib.pyplot as plt
import math

'''Initializing global variables'''
# Bridge setup -->
# section_end -- wheel_spacing -- cart_spacing -- wheel_spacing -- cart_spacing -- wheel_spacing -- section_end

section_end = 172
wheel_spacing = 176
cart_spacing = 164

total_train_load = 452.0
wheel_load = total_train_load / 6.0
wheel_loads = None # A list 6 numbers for case 2


ply_thickness = 1.27


# dimensions that can be changed for different iterations
top_flange_width = 100.0 # at least 100 mm
top_flange_height = 2 * ply_thickness
bottom_flange_width = 49.0
bottom_flange_height = ply_thickness
web_height = 100.0 # must be multiple of 20, max 200 mm
web_width = ply_thickness
glue_height = ply_thickness
glue_width = 12.0
diaphragm_spacing = 1200 /9 # 8 diaphragms for 1200 mm bridge
num_diaphragm_flanges = 3


overall_height = web_height + top_flange_height
bottom_width = bottom_flange_width + 2 * web_width


sigma_tens_capacity = 30.0
sigma_comp_capacity = 6.0
tau_max_capacity = 4.0
tau_glue_capacity = 2.0


E_cardboard = 4000.0
nu_cardboard = 0.2


max_load = 0.0


""" Set the load case """


def set_load_case_1():
    """ Load case 1: use 400N equally distributed over 6 wheels"""
    global wheel_loads, total_train_load
    P = total_train_load / 6.0
    wheel_loads = [P] * 6


def set_load_case_2_pass(F_light, F_heavy, L, loco_front=True):


    global wheel_loads

    loco_axle    = L / 2.0
    light_axle   = F_light / 2.0
    heavy_axle   = F_heavy / 2.0

    wheel_loads = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

    if loco_front:
        # Order along bridge: [L, light, heavy]
        # wheels 0-1 = loco, 2-3 = light freight, 4-5 = heavy freight
        wheel_loads[0] = loco_axle
        wheel_loads[1] = loco_axle
        wheel_loads[2] = light_axle
        wheel_loads[3] = light_axle
        wheel_loads[4] = heavy_axle
        wheel_loads[5] = heavy_axle
    else:
        # Locomotive at right: [heavy, light, L]
        wheel_loads[0] = heavy_axle
        wheel_loads[1] = heavy_axle
        wheel_loads[2] = light_axle
        wheel_loads[3] = light_axle
        wheel_loads[4] = loco_axle
        wheel_loads[5] = loco_axle


'''Part 1-3'''

def wheel_positions():
    ''' Helper function to set the positions of the 6 wheels measured from
    the left end of the carriage. '''
    # using the pattern described above
    segments = [
        section_end,
        wheel_spacing,
        cart_spacing,
        wheel_spacing,
        cart_spacing,
        wheel_spacing,
        section_end
    ]

    x = 0
    cumulative = []
    for seg in segments:
        x += seg
        cumulative.append(x)

    wheel_positions = cumulative[:6]  # last segment_end has no wheel
    L_car = cumulative[-1]           # total carriage length
    return wheel_positions, L_car

def forces_for_offset(offset_mm, L_beam_mm):
    # Get wheel positions relative to the carriage
    wheel_rel, L_car = wheel_positions()

    # decide which load to use
    global wheel_loads, wheel_load

    # if no per wheel loads defined, default to equal
    if wheel_loads is None:
        set_load_case_1()

    absolute_position = [0.0] * 6
    i = 0
    while i < 6:
        absolute_position[i] = offset_mm + wheel_rel[i]
        i += 1

    active_positions= []
    active_loads = []

    i = 0
    while i < 6:
        x_abs = absolute_position[i]
        if 0.0 <= x_abs <= L_beam_mm:
            active_positions.append(x_abs)
            active_loads.append(wheel_loads[i])
        i += 1

    if len(active_positions) == 0:
        forces = {0.0 :0.0, L_beam_mm :0.0}
        return forces

    # Total downward load
    total_load = 0.0
    i = 0
    while i < len(active_loads):
        total_load += active_loads[i]
        i += 1

    # Reaction forces
    moment_sum = 0.0
    i = 0
    while i < len(active_positions):
        moment_sum += active_loads[i] * active_positions[i]
        i += 1

    RB = moment_sum / L_beam_mm
    RA = total_load - RB

    forces = {}
    forces[0.0] = RA
    forces[L_beam_mm] = RB

    # Add 6 wheel forces (downwards)
    i = 0
    while i < len(active_positions):
        xw = active_positions[i]
        Pw = active_loads[i]
        if xw not in forces:
            forces[xw] = 0.0
        forces[xw] -= Pw
        i += 1

    return forces

def moving_load_envelopes(L_beam_mm, dx_offset=20, dx_x=20):
    """
    As the train moves along the beam and compute the maximum shear (V)
    and bending moment (M) at each x position.
    """
    wheel_rel, L_car = wheel_positions()

    x_grid = []
    x = 0
    while x <= L_beam_mm:
        x_grid.append(x)
        x += dx_x

    # Prepare lists for max V and M
    maxV = []
    maxM = []
    for _ in x_grid:
        maxV.append(0.0)
        maxM.append(0.0)

    # Train slides from far left (car off the beam)
    # to far right
    offset_min = -L_car
    offset_max = L_beam_mm
    offset = offset_min

    # Slide carriage along beam
    while offset <= offset_max:

        # do wheel & support forces for this offset
        forces = forces_for_offset(offset, L_beam_mm)

        # Check the shear and moment at every x position
        for i in range(len(x_grid)):
            x_here = x_grid[i]

            Vx, Mx = shear_moment_at_x(forces, x_here)

            # Update max envelopes
            if abs(Vx) > abs(maxV[i]):
                maxV[i] = Vx

            if abs(Mx) > abs(maxM[i]):
                maxM[i] = Mx

        offset += dx_offset

    return x_grid, maxV, maxM


def shear_moment_at_x(forces, x):
    """
    Calculate shear V(x) and bending moment M(x) at position x,
    using the equilibrium of the segment to the left of x.
    """
    V = 0.0
    M = 0.0
    for pos, F in forces.items():
        if pos <= x:
            V += F
            M += F * (x - pos)
    return V, M


def plot_envelopes(x_grid, maxV, maxM):
    '''Plotting the shear and bending moments'''
    plt.figure()
    plt.plot(x_grid, maxV)
    plt.xlabel("x along beam (mm)")
    plt.ylabel("Shear envelope V(x) [N]")
    plt.title("Maximum Shear Envelope for Moving Train")
    plt.grid(True)

    plt.figure()
    plt.plot(x_grid, maxM)
    plt.xlabel("x along beam (mm)")
    plt.ylabel("Moment envelope M(x) [N·mm]")
    plt.title("Maximum Bending Moment Envelope for Moving Train")
    plt.grid(True)

    plt.show()

def plot_sfd_bmd_for_fixed_train(L_beam_mm, offset_mm=0.0, dx_x=20):
    '''SFD and BMD for one fixed train location '''

    forces = forces_for_offset(offset_mm, L_beam_mm)

    x_vals = []
    V_vals = []
    M_vals = []

    x = 0.0
    while x <= L_beam_mm:
        Vx, Mx = shear_moment_at_x(forces, x)
        x_vals.append(x)
        V_vals.append(Vx)
        M_vals.append(Mx)
        x += dx_x

    # Shear Force Diagram V(x)
    plt.figure()
    plt.plot(x_vals, V_vals)
    plt.xlabel("x along beam (mm)")
    plt.ylabel("Shear V(x) [N]")
    plt.title("Shear Force Diagram V(x) for Train at Fixed Location")
    plt.grid(True)

    # Bending Moment Diagram M(x)
    plt.figure()
    plt.plot(x_vals, M_vals)
    plt.xlabel("x along beam (mm)")
    plt.ylabel("Moment M(x) [N·mm]")
    plt.title("Bending Moment Diagram M(x) for Train at Fixed Location")
    plt.grid(True)

    plt.show()

def find_max_moment_case(L_beam_mm, dx_offset=1, dx_x=5):
    # Find the train position and bridge location where |M(x)| is maximum
    wheel_rel, L_car = wheel_positions()

    offset_min = -L_car
    offset_max = L_beam_mm

    best_M = 0.0
    best_x = 0.0
    best_offset = None

    offset = offset_min
    while offset <= offset_max:
        forces = forces_for_offset(offset, L_beam_mm)

        x = 0.0
        while x <= L_beam_mm:
            Vx, Mx = shear_moment_at_x(forces, x)
            if abs(Mx) > abs(best_M):
                best_M = Mx
                best_x = x
                best_offset = offset
            x += dx_x

        offset += dx_offset

    print("Max |M(x)| across all train positions:")
    print("  M_max =", best_M, "N·mm at x =", best_x, "mm")
    print("  Train offset (left end from left support) =", best_offset, "mm")

    if best_offset is not None:
        front_wheel_rel = max(wheel_rel)
        front_wheel_abs = best_offset + front_wheel_rel
        print("  Front wheel absolute position =", front_wheel_abs, "mm from left support")

    return best_M, best_x, best_offset

def find_max_shear_case(L_beam_mm, dx_offset=1, dx_x=5):
    # Find the train position and bridge location where |V(x)| is maximum

    wheel_rel, L_car = wheel_positions()

    offset_min = -L_car
    offset_max = L_beam_mm

    best_v = 0.0
    best_x = 0.0
    best_offset = None

    offset = offset_min
    while offset <= offset_max:
        forces = forces_for_offset(offset, L_beam_mm)

        x = 0.0
        while x <= L_beam_mm:
            Vx, Mx = shear_moment_at_x(forces, x)
            if abs(Vx) > abs(best_v):
                best_v = Vx
                best_x = x
                best_offset = offset
            x += dx_x

        # train must move forward
        offset += dx_offset

    print("Max |V(x)| across all train positions:")
    print("  V_max =", best_v, "N at x =", best_x, "mm")
    print("  Train offset (left end from left support) =", best_offset, "mm")

    if best_offset is not None:
        # The front wheel is the RIGHTMOST wheel
        front_wheel_rel = max(wheel_rel)
        front_wheel_abs = best_offset + front_wheel_rel
        print("  Front wheel absolute position =", front_wheel_abs, "mm from left support")

    return best_v, best_x, best_offset

# ---------------------------------------------------
'''Part 4: Bridge cross-section geometry (Design 0)'''
# All dimensions in mm for Design 0

def b_of_x(x):
    '''Overall section width b(x)'''
    return top_flange_width

def h_of_x(x):
    '''Overall section height h(x)'''
    return overall_height

def t_of_x(x):
    '''Wall thickness t(x)'''
    return ply_thickness
# ---------------------------------------------------
'''Part 5: Cross-section properties of the bridge (Design 0)'''
def section_properties_at_x(x):
    """Return ybar, Q_cent, Q_glue, I for the Design 0 cross-section using globals."""

    tw = top_flange_width
    th = top_flange_height
    bw = bottom_flange_width
    bh = bottom_flange_height
    wh = web_height
    ww = web_width
    gh = glue_height
    gw = glue_width
    oh = overall_height

    H = web_height

    # areas
    A1 = tw * th       # top flange
    A2 = ww * wh           # left web
    A3 = ww * wh           # right web
    A4 = gw * gh         # inner top left
    A5 = gw * gh         # inner top right
    A6 = bw * bh        # bottom flange

    # centroids from bottom
    y1 = oh - th /2.0
    y2 = wh /2.0
    y3 = y2
    y4 = wh - gh /2.0
    y5 = y4
    y6 = bh /2.0

    # total area
    A_total = A1 + A2 + A3 + A4 + A5 + A6

    # NA location
    ybar = (A1 *y1 + A2 *y2 + A3 *y3 + A4 *y4 + A5 *y5 + A6 *y6) / A_total

    # MOI helper
    def I_rect(b, h):
        return b * h** 3 / 12.0

    # 2nd moment of area
    I1 = I_rect(tw, th) + A1 * (y1 - ybar) ** 2
    I2 = I_rect(ww, wh) + A2 * (y2 - ybar) ** 2
    I3 = I_rect(ww, wh) + A3 * (y3 - ybar) ** 2
    I4 = I_rect(gw, gh) + A4 * (y4 - ybar) ** 2
    I5 = I_rect(gw, gh) + A5 * (y5 - ybar) ** 2
    I6 = I_rect(bw, bh) + A6 * (y6 - ybar) ** 2

    I_total = I1 + I2 + I3 + I4 + I5 + I6

    # Q_cent ABOVE NEUTRAL AXIS
    Q_cent = 0.0

    # Q_cent1
    if wh >= ybar:  # all of A1 is above ybar
        Q_cent += A1 * (y1 - ybar)

    if wh < ybar:  # some of A1 is below ybar
        h_A1_above = oh - ybar
        A1_above = tw * h_A1_above
        A1y_above = ((oh - (h_A1_above / 2.0)) - ybar)
        Q_cent += A1_above * A1y_above

    # Q_cent2
    if wh > ybar:  # some of A2 is below ybar
        h_A2_above = wh - ybar
        A2_above = ww * h_A2_above
        A2y_above = ((wh - (h_A2_above / 2.0)) - ybar)
        Q_cent += A2_above * A2y_above

    # Q_cent3
    if wh > ybar:  # some of A3 is below ybar
        h_A3_above = wh - ybar
        A3_above = ww * h_A3_above
        A3y_above = ((wh - (h_A3_above / 2.0)) - ybar)
        Q_cent += A3_above * A3y_above

    # Q_cent4
    if (wh - gh) >= ybar:  # all of A4 is above ybar
        Q_cent += A4 * (y4 - ybar)

    if (wh - gh) < ybar < wh:  # some of A4 is below ybar
        h_A4_above = wh - ybar
        A4_above = gw * h_A4_above
        A4y_above = ((wh - (h_A4_above / 2.0)) - ybar)
        Q_cent += A4_above * A4y_above

    # Q_cent5
    if (wh - gh) >= ybar:  # all of A5 is above ybar
        Q_cent += A5 * (y5 - ybar)

    if (wh - gh) < ybar < wh:  # some of A5 is below ybar
        h_A5_above = wh - ybar
        A5_above = gw * h_A5_above
        A5y_above = ((wh - (h_A5_above / 2.0)) - ybar)
        Q_cent += A5_above * A5y_above

    # Q_cent6
    if bh > ybar:
        h_A6_above = bh - ybar
        A6_above = bw * h_A6_above
        A6y_above = (bh - (h_A6_above / 2.0) - ybar)
        Q_cent += A6_above * A6y_above

    # Compute Q_cent
    if ybar == oh:
        Q_cent = 0.0

    # Q_glue at web-flange interface
    Q_glue = 0.0

    if wh >= ybar:  # all of top flange (A1) is above ybar
        Q_glue += A1 * (y1 - ybar)

    if wh < ybar:  # some of top flange (A1) is below ybar
        h_A1_above = oh - ybar
        A1_above = tw * h_A1_above
        A1y_above = ((oh - (h_A1_above / 2.0)) - ybar)
        Q_glue += A1_above * A1y_above

    return ybar, Q_cent, Q_glue, I_total

# ---------------------------------------------------
'''Part 6: Applied stresses of the bridge (Design 0)'''

def stresses_from_envelope(L_beam_mm):
    x_grid, maxV, maxM = moving_load_envelopes(L_beam_mm)

    sigma_top_list = []
    sigma_bot_list = []
    tau_cent_list = []
    tau_glue_list = []

    # Loop by index instead of zip
    for i in range(len(x_grid)):
        x = x_grid[i]
        V = maxV[i]
        M = maxM[i]

        ybar, Q_cent, Q_glue, I = section_properties_at_x(x)
        ww = web_width
        gw = glue_width
        oh = overall_height
        # Distances to top & bottom fibers
        c_top = oh - ybar
        c_bot = ybar

        # Bending stresses
        sigma_top = -M * c_top / I
        sigma_bot = M * c_bot / I

        # Shear stress
        tau_cent = V * Q_cent / (I * (2 * ww))
        tau_glue = V * Q_glue / (I * (2 * gw))

        sigma_top_list.append(sigma_top)
        sigma_bot_list.append(sigma_bot)
        tau_cent_list.append(tau_cent)
        tau_glue_list.append(tau_glue)

    return x_grid, sigma_top_list, sigma_bot_list, tau_cent_list, tau_glue_list

# PART 7 — BUCKLING FORMULAS

def buckling_capacities(L_beam_mm):
    x_grid, maxV, maxM = moving_load_envelopes(L_beam_mm)

    sigma_top_list = []
    sigma_bot_list = []
    tau_cent_list = []
    tau_glue_list = []

    # Loop by index instead of zip
    for i in range(len(x_grid)):
        x = x_grid[i]
        V = maxV[i]
        M = maxM[i]

        th = top_flange_height
        tw = top_flange_width
        bw = bottom_flange_width
        wh = web_height
        ww = web_width
        ds = diaphragm_spacing
        ybar, Q_cent, Q_glue, I = section_properties_at_x(x)

        # correct b values
        b_between = bw
        b_tip = (tw - bw - 2 * ww) / 2
        b_web = wh - ybar

        # Case #5 — flange between webs
        sigma_buck1 = (4 * math.pi ** 2 * E_cardboard) / (12 * (1 - nu_cardboard ** 2)) * (th / b_between) ** 2

        # Case #6 — flange tips
        sigma_buck2 = (0.425 * math.pi ** 2 * E_cardboard) / (12 * (1 - nu_cardboard ** 2)) * (th / b_tip) ** 2

        # Case #7 — web flexural buckling
        sigma_buck3 = (6 * math.pi ** 2 * E_cardboard) / (12 * (1 - nu_cardboard ** 2)) * (ww / b_web) ** 2

        # Web shear buckling
        tau_buck = (5 * math.pi ** 2 * E_cardboard) / (12 * (1 - nu_cardboard ** 2)) * ((ww / wh) ** 2 + (ww / ds) ** 2)

    return sigma_buck1, sigma_buck2, sigma_buck3, tau_buck

# PART 8 — FACTORS OF SAFETY

def FOS_using_max_cases(L_beam_mm):
    Mmax, xm, _ = find_max_moment_case(L_beam_mm)
    Vmax, xV, _ = find_max_shear_case(L_beam_mm)

    ybar, Q_cent, Q_glue, I = section_properties_at_x(xm)

    ww = web_width
    gw = glue_width
    oh = overall_height

    c_top = oh - ybar
    c_bot = ybar

    sigma_top = -Mmax * c_top / I
    sigma_bot = Mmax * c_bot / I

    (sigma_b1, sigma_b2, sigma_b3, tau_buck) = buckling_capacities(L_beam_mm)

    FOStens = sigma_tens_capacity / abs(sigma_bot)
    FOScomp = sigma_comp_capacity / abs(sigma_top)
    FOSbuck1 = sigma_b1 / abs(sigma_top)
    FOSbuck2 = sigma_b2 / abs(sigma_top)
    FOSbuck3 = sigma_b3 / abs(sigma_top)

    ybarV, Q_centV, Q_glueV, IV = section_properties_at_x(xV)
    tau_cent = Vmax * Q_centV / (IV * (2 * ww))
    tau_glue = Vmax * Q_glueV / (IV * 2 * gw)

    FOSshear = tau_max_capacity / abs(tau_cent)
    FOSglue = tau_glue_capacity / abs(tau_glue)
    FOSshear_buck = tau_buck / abs(tau_cent)

    print("\n=== FINAL FOS RESULTS ===")
    print("Tension of walls:", FOStens)
    print("Compression of walls:", FOScomp)
    print("Shear of walls:", FOSshear)
    print("Shear of fastening:", FOSglue)
    print("Buckling between webs:", FOSbuck1)
    print("Buckling of tips:", FOSbuck2)
    print("Web buckling (flexural):", FOSbuck3)
    print("Web shear buckling:", FOSshear_buck)

    minFOS = FOStens
    if FOScomp < minFOS: minFOS = FOScomp
    if FOSbuck1 < minFOS: minFOS = FOSbuck1
    if FOSbuck2 < minFOS: minFOS = FOSbuck2
    if FOSbuck3 < minFOS: minFOS = FOSbuck3
    if FOSshear < minFOS: minFOS = FOSshear
    if FOSglue < minFOS: minFOS = FOSglue
    if FOSshear_buck < minFOS: minFOS = FOSshear_buck

    return minFOS

def plot_failure_capacities(L_beam_mm):
    x_grid, maxV, maxM = moving_load_envelopes(L_beam_mm)
    x_s, sigma_top, sigma_bot, tau__cent_list, tau_glue_list = stresses_from_envelope(L_beam_mm)

    sigma_b1, sigma_b2, sigma_b3, tau_buck = buckling_capacities(L_beam_mm)

    # compute FOS at every x
    FOStens_list = []
    FOScomp_list = []
    FOSbuck1_list = []
    FOSbuck2_list = []
    FOSbuck3_list = []
    FOSshear_list = []
    FOSglue_list = []
    FOSshear_buck_list = []

    for i in range(len(x_grid)):
        s_top = sigma_top[i]
        s_bot = sigma_bot[i]
        tau_cent = tau_cent_list[i]
        tau_glue = tau_glue_list[i]
        Vx = maxV[i]
        Mx = maxM[i]

        # Avoid division by zero
        if abs(s_bot) > 0:
            FOStens_list.append(sigma_tens_capacity / abs(s_bot))
        else:
            FOStens_list.append(float("inf"))

        if abs(s_top) > 0:
            FOScomp_list.append(sigma_comp_capacity / abs(s_top))
            FOSbuck1_list.append(sigma_b1 / abs(s_top))
            FOSbuck2_list.append(sigma_b2 / abs(s_top))
            FOSbuck3_list.append(sigma_b3 / abs(s_top))
        else:
            FOScomp_list.append(float("inf"))
            FOSbuck1_list.append(float("inf"))
            FOSbuck2_list.append(float("inf"))
            FOSbuck3_list.append(float("inf"))

        if abs(tau_cent) > 0:
            FOSshear_list.append(tau_max_capacity / abs(tau_cent))
            FOSshear_buck_list.append(tau_buck / abs(tau_cent))
        else:
            FOSshear_list.append(float("inf"))
            FOSshear_buck_list.append(float("inf"))

        if abs(tau_glue) > 0:
            FOSglue_list.append(tau_glue_capacity / abs(tau_glue))
        else:
            FOSglue_list.append(float("inf"))

    # compute failure envelopes
    Mfail_tens = [FOStens_list[i] * maxM[i] for i in range(len(x_grid))]
    Mfail_comp = [FOScomp_list[i] * maxM[i] for i in range(len(x_grid))]
    Mfail_buck1 = [FOSbuck1_list[i] * maxM[i] for i in range(len(x_grid))]
    Mfail_buck2 = [FOSbuck2_list[i] * maxM[i] for i in range(len(x_grid))]
    Mfail_buck3 = [FOSbuck3_list[i] * maxM[i] for i in range(len(x_grid))]

    Vfail_shear = [FOSshear_list[i] * maxV[i] for i in range(len(x_grid))]
    Vfail_glue = [FOSglue_list[i] * maxV[i] for i in range(len(x_grid))]
    Vfail_buckV = [FOSshear_buck_list[i] * maxV[i] for i in range(len(x_grid))]

    # plot it!
    plt.figure()
    plt.plot(x_grid, maxM, label="Applied Moment M(x)", color="black")
    plt.plot(x_grid, Mfail_tens, label="Flexural Tension Capacity")
    plt.plot(x_grid, Mfail_comp, label="Flexural Compression Capacity")
    plt.plot(x_grid, Mfail_buck1, label="Buckling Case 1")
    plt.plot(x_grid, Mfail_buck2, label="Buckling Case 2")
    plt.plot(x_grid, Mfail_buck3, label="Buckling Case 3")
    plt.title("Moment Failure Capacities Mfail(x)")
    plt.xlabel("x (mm)")
    plt.ylabel("Moment (N·mm)")
    plt.grid(True)
    plt.legend()

    # shear
    plt.figure()
    plt.plot(x_grid, maxV, label="Applied Shear V(x)", color="black")
    plt.plot(x_grid, Vfail_shear, label="Shear Failure Capacity")
    plt.plot(x_grid, Vfail_glue, label="Glue Failure Capacity")
    plt.plot(x_grid, Vfail_buckV, label="Shear Buckling Capacity")
    plt.title("Shear Failure Capacities Vfail(x)")
    plt.xlabel("x (mm)")
    plt.ylabel("Shear (N)")
    plt.grid(True)
    plt.legend()

    plt.show()


def loop_load_case_2(L_beam_mm, F0=135.0, loco_front=True, max_passes=20):
    """Simulate load case 2 passes until FOS < 1
    F0 = base freight weight for the first LC2 pass"""
    F_light = F0
    F_heavy = F0
    F_heavy_prev = F_heavy
    global max_load

    pass_num = 1

    print("Load case pass loop:")
    while pass_num <= max_passes:
        if pass_num == 1:
            L = 1.35 * F_light
        else:
            if pass_num == 2:
                F_light = F0
            else:
                F_light = F_heavy_prev
            F_heavy = 1.10 * F_light
            F_heavy_prev = F_heavy
            L = 1.38 * F_heavy

        set_load_case_2_pass(F_light, F_heavy, L, loco_front=loco_front)

        minFOS = FOS_using_max_cases(L_beam_mm)
        total_load = L + F_light + F_heavy

        print(f"\n--- Pass {pass_num} ---")
        print(f"  Freight light: {F_light:.2f} N")
        print(f"  Freight heavy: {F_heavy:.2f} N")
        print(f"  Locomotive:    {L:.2f} N")
        print(f"  Total train:   {total_load:.2f} N")
        print(f"  min FOS:       {minFOS:.3f}")

        if minFOS < 1.0:
            print("\n Predicted failure at this pass.")
            max_load = total_load
            break
        pass_num += 1

        if pass_num > max_passes:
            print("\n Reached max_passes without predicted failure")


def surface_area():
    # length must be at least 1250 mm
    # must have a 60mm long flat portion at the bottom of each end of the bridge
    L = 1250  # length of bridge in mm
    SA = 0.0  # surface area in mm^2

    # top flange
    SA += top_flange_width * L * (top_flange_height / ply_thickness)

    # webs (two sides)
    SA += 2 * web_height * L * (web_width / ply_thickness)

    # glue tabs (two sides)
    SA += 2 * glue_width * L * (glue_height / ply_thickness)

    # bottom flange
    SA += bottom_flange_width * L * (bottom_flange_height / ply_thickness)

    # diaphragms
    num_diaphragms = (1200 / diaphragm_spacing) - 1
    SA += num_diaphragms * ((web_height - glue_height - bottom_flange_height) * bottom_flange_width)

    # diaphragm flanges
    if num_diaphragm_flanges == 2:
        SA += num_diaphragms * 2 * (web_height - glue_height - bottom_flange_height) * 7
    if num_diaphragm_flanges == 3:
        SA += num_diaphragms * 2 * (web_height - glue_height - bottom_flange_height) * 7
        SA += num_diaphragms * 1 * bottom_flange_width

    # check this design is within constraints
    if SA >= 826008:
        print("Warning: Surface area exceeds maximum allowed (826,008 mm^2)")

    return SA

def strength_to_weight_ratio(max_load, surface_area):
    # max_fail_load in N
    # surface_area in mm^2
    SWR = max_load / surface_area
    return SWR

if __name__ == "__main__":
    # ---- CHOOSE LOAD CASE HERE ----
    # Load Case 1 (400 N total, equal axles):
    # set_load_case_1()

    wheel_rel, L_car = wheel_positions()
    L_beam_mm = 1200

    x_s, sigma_top, sigma_bot, tau_cent_list, tau_glue_list = stresses_from_envelope(L_beam_mm)
    # plot_failure_capacities(L_beam_mm)
    print(loop_load_case_2(L_beam_mm, F0=135.0, loco_front=True))
    print("Surface area (mm^2):", surface_area())
    print("Strength-to-weight ratio (N/mm^2):", strength_to_weight_ratio(max_load, surface_area()))
    print("\n===== DONE =====")