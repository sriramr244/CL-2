from scipy.integrate import solve_ivp, odeint
from math import cos, sin, tan
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from flight_simulator import flight_simulator
import os
flight_sim = flight_simulator()


del_u = 0
w = 0
q = 0.15
del_pitch = 0
v = 0
p = 0
r = 0
roll = 0.12
yaw = 0
state = [del_u, w, q, del_pitch, v, p, r, roll, yaw]

t_start = 0.0
t_end = 800
dt = 0.05
t_span = np.arange(t_start, t_end, dt)

flight_sim.simulate_flight_dynamics(state, t_span)

flight_sim.plot("Results")
print("Saved the plot in the Results directory")
flight_sim.store_csv("Results", "out_data")
print("Saved the data in the Results directory")

print(len(flight_sim.t))
