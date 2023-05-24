from scipy.integrate import solve_ivp, odeint
from math import cos, sin, tan
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
class flight_simulator():

  def __init__(self, initialize_through_file = False, initializer_path = None, 
               set_input_aileron = False, input_aileron = None, 
               set_input_pitch = False, input_pitch = None,
               set_input_thrust = False, input_thrust = None,
               set_input_rudder = False, input_rudder = None):
    if initialize_through_file:
      self.initializer_file(initializer_path)
    else:
        self.t_span = None
        self.sol = None
        self.W = 2.83176 * (10**6) 
        self.c_bar = 8.234
        self.S = 511
        self.b = 59.64
        self.Ixx = 0.247 * (10**8)
        self.Iyy = 0.449 * (10**8)
        self.Izz = 0.673 * (10**8)
        self.Ixz = -0.212 * (10**8)
        self.u_zero = 235.9
        self.rho = 0.3045
        self.theta_zero = 0
        self.g = 9.81
        self.m = 600000
        self.Xu = -1.98 * (10**3)
        self.Xw = 4.025 * (10**3)
        self.Xq = 0
        self.Xwdot = 0
        self.X_del_e = -16.5299
        self.X_del_th = 849528

        self.Zu = -2.595 * (10**4)
        self.Zw = -9.030 * (10**4)
        self.Zq = -4.524 * (10**5)
        self.Zwdot = 1.909 * (10**3)
        self.Z_del_e = -1.5794 * (10**6)
        self.Z_del_th = 0

        self.Mu = 1.593 * (10**4)
        self.Mw = - 1.563 * (10**4)
        self.Mq = -1.521 * (10**7)
        self.Mwdot = -1.702 * (10**4)
        self.M_del_e = -5.204 * (10**7)
        self.M_del_th = 0


        self.Y_v = -1.610 * (10**4)
        self.Y_p = 0
        self.Y_r = 0
        self.Y_del_a = 0
        self.Y_del_r = -4.9616 * (10**5)

        self.L_v = -3.062 * (10**5)
        self.L_p = -1.076 * (10**7)
        self.L_r = 9.925 * (10**6)
        self.L_del_a = -3.5323 * (10**6)
        self.L_del_r = 1.8013 * (10**6)

        self.N_v = 2.131 * (10**5)
        self.N_p = -1.330 * (10**6)
        self.N_r = -8.934 * (10**6)
        self.N_del_a = -5.0945 * (10**4)
        self.N_del_r = -3.2457 * (10**7)
        self.set_input_aileron = set_input_aileron
        if self.set_input_aileron:
          self.input_aileron = input_aileron
        
        self.set_input_pitch = set_input_pitch
        if self.set_input_pitch:
          self.input_pitch = input_pitch
        
        self.set_input_thrust = set_input_thrust
        if self.set_input_thrust:
          self.input_thrust = input_thrust

        self.set_input_rudder = set_input_rudder
        if self.set_input_rudder:
          self.input_rudder = input_rudder

        self.inputs = {}
        self.inputs['Elevator'] = []
        self.inputs['Thrust'] = []
        self.inputs['Aileron'] = []
        self.inputs['Rudder'] = []

        self.I_dash_x = ((self.Ixx * self.Izz) - (self.Ixz ** 2)) / self.Izz
        self.I_dash_z = ((self.Ixx * self.Izz) - (self.Ixz ** 2)) / self.Ixx
        self.I_dash_x_z = self.Ixz / ((self.Ixx * self.Izz) - (self.Ixz ** 2))
        self.i = 0
        self.t = []
        
          

  def initialize_through_file(self, path):
    #future reference
    pass

  def Long_Lat_ode(self, state, t):
    u = []
    self.t.append(t)
    if self.set_input_pitch:
      ele = self.input_pitch(t)
      self.inputs['Elevator'].append(ele)
      u.append([ele])
    else:
      self.inputs['Elevator'].append(0)
      u.append([0])
    

    if self.set_input_thrust:
      thrust = self.input_thrust(t)
      self.inputs['Thrust'].append(thrust)
      u.append([thrust])
    else:
      self.inputs['Thrust'].append(0)
      u.append([0])

    if self.set_input_aileron:
      aileron = self.input_aileron(t)
      self.inputs['Aileron'].append(aileron)
      u.append([aileron])
    else:
      self.inputs['Aileron'].append(0)
      u.append([0])
    
    if self.set_input_rudder:
      rudder = self.input_rudder(t)
      u.append([rudder])
      self.inputs['Rudder'].append(rudder)
    else:
      self.inputs['Rudder'].append(0)
      u.append([0])

    
    #out = np.zeros(len(state))
    a00 = self.Xu/self.m
    a01 = self.Xw/self.m
    a02 = 0
    a03 = -self.g * cos(self.theta_zero)
    a10 = self.Zu / (self.m - self.Zwdot)
    a11 =  self.Zw / (self.m - self.Zwdot) 
    a12 = (self.Zq + (self.m * (self.u_zero))) / (self.m - self.Zwdot)
    a13 = - ((self.m * sin(self.theta_zero)) / (self.m - self.Zwdot))
    a20 = (1/self.Iyy) * (self.Mu + ((self.Mwdot * self.Zu) / (self.m - self.Zwdot)))
    a21 = (1/self.Iyy) * (self.Mw + ((self.Mwdot * self.Zw) / (self.m - self.Zwdot)))
    a22 = (1/self.Iyy) * (self.Mq + (((self.Mwdot * (self.Zq + (self.m * self.u_zero)))) / (self.m - self.Zwdot)))
    a23 = (self.Mwdot * self.m * self.g * sin(self.theta_zero)) / (self.Iyy * (self.m - self.Zwdot))
    a30 = 0
    a31 = 0
    a32 = 1
    a33 = 0
    

    
    A = np.matrix([[a00, a01, a02, a03], 
                  [a10, a11, a12, a13], 
                  [a20, a21, a22, a23], 
                  [a30, a31, a32, a33]])
    
    b00 = self.X_del_e / self.m
    b01 = self.X_del_th / self.m
    b10 = self.Z_del_e / (self.m - self.Zwdot)
    b11 = self.Z_del_th / (self.m - self.Zwdot)
    b20 = (self.M_del_e / self.Iyy) + ((self.Mwdot * self.Z_del_e) / (self.Iyy * (self.m - self.Zwdot)))
    b21 = (self.M_del_th / self.Iyy) + ((self.Mwdot * self.Z_del_th) / (self.Iyy * (self.m - self.Zwdot)))
    b30 = 0
    b31 = 0
    B = np.matrix([[b00, b01], 
                  [b10, b11], 
                  [b20, b21], 
                  [0, 0]])
    

    c00 = self.Y_v/self.m
    c01 = self.Y_p/self.m
    c02 = (self.Y_r/self.m) - (self.u_zero)
    c03 = self.g * cos(self.theta_zero)
    c04 = 0
    c10 = (self.L_v / self.I_dash_x) + (self.I_dash_x_z * self.N_v)
    c11 = (self.L_p / self.I_dash_x) + (self.I_dash_x_z * self.N_p)
    c12 = (self.L_r / self.I_dash_x) + (self.I_dash_x_z * self.N_r)
    c13 = 0
    c14 = 0
    c20 = (self.L_v * self.I_dash_x_z) + (self.N_v / self.I_dash_z)
    c21 = (self.L_p * self.I_dash_x_z) + (self.N_p / self.I_dash_z)
    c22 = (self.L_r * self.I_dash_x_z) + (self.N_r / self.I_dash_z)
    c23 = 0
    c24 = 0
    c30 = 0
    c31 = 1
    c32 = tan(self.theta_zero)
    c33 = 0
    c34 = 0
    c40 = 0
    c41 = 0
    c42 = 1/cos(self.theta_zero)
    c43 = 0
    c44 = 0
    
    C = np.matrix([[c00, c01, c02, c03, c04], 
                  [c10, c11, c12, c13, c14], 
                  [c20, c21, c22, c23, c24], 
                  [c30, c31, c32, c33, c34], 
                  [c40, c41, c42, c43, c44]])
    d00 = self.Y_del_a / self.m
    d01 = self.Y_del_r / self.m
    d10 = (self.L_del_a / self.I_dash_x) + (self.I_dash_x_z * self.N_del_a)
    d11 = (self.L_del_r / self.I_dash_x) + (self.I_dash_x_z * self.N_del_r)
    d20 = (self.I_dash_x_z * self.L_del_a) + (self.N_del_a / self.I_dash_z)
    d21 = (self.I_dash_x_z * self.L_del_a) + (self.N_del_a / self.I_dash_z) 
    d30 = 0
    d31 = 0
    d40 = 0
    d41 = 0
    
    D = np.matrix([[d00, d01], 
                  [d10, d11], 
                  [d20, d21], 
                  [0, 0],
                  [0, 0]])
      
    state_long = np.array(state[:4]).reshape(-1, 1)
    u_long = np.array(u[:2])
    out_long = np.dot(A,state_long) + np.dot(B, u_long)

    state_lat = np.matrix(state[4:]).reshape(-1,1)
    u_lat = np.matrix(u[2:])


    out_lat = C*state_lat + D*u_lat

    out = []

    for i in out_long:
      out.append(i)
    for i in out_lat:
      out.append(i)
    out = np.array(out)
    out = out.reshape(1, -1)[0]
    #print(out)
    return out



  def simulate_flight_dynamics(self, state, t_span):
    # Integrate ODEs
    #sol = solve_ivp(Long_Lat_ode, [t_start, t_end], state, t_eval=t_span)
    self.sol = odeint(self.Long_Lat_ode, state, t_span)
    self.t_span = t_span

  def plot(self, path):
    try:
      if self.sol == None:
        print("Please simulate first")
        return
    except:
      sol = self.sol
      variables = ['del_u', 'w', 'q', 'del_pitch', 'v', 'p', 'r', 'roll', 'yaw']

      for i, var in enumerate(variables):
          plt.figure()
          plt.plot(self.t_span, sol[:, i])
          plt.xlabel('Time')
          plt.ylabel(var)
          plt.title(f'{var} vs Time')
          plt.savefig(os.path.join(path,str(var)+".jpg"))

  def store_csv(self, dir, fname):
    try:
      if self.sol == None:
        print("Please simulate first")
        return
    except:
      
      df = pd.DataFrame()
      '''
      for key, values in self.inputs.items():
        df[key] = values
      '''
      variables = ['del_u', 'w', 'q', 'del_pitch', 'v', 'p', 'r', 'roll', 'yaw']

      for i in range(0, len(variables)):
        df[variables[i]] = self.sol[:,i]
      df['t_span'] = self.t_span
      df.to_csv(os.path.join(dir, fname+".csv"))
    return