# -*- coding: utf-8 -*-
"""E21Project.ipynb

Original file is located at
    https://colab.research.google.com/drive/1LlOXY0nB7P57IEg7uXoL9YNZp9rHz-Vs
"""

#columns in matrix A
#(count of 1,2,...i)+1

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

r_in = 0.00079375
r_out = 0.0015875
dr = (r_out - r_in) /10
dt = 0.0002
rho_ins = 1
k_ins = .15 #Wm/k
k_cond = 26.4 #W/mk
density_cond = 6250 #kg/m^3
specific_heat_cond = 350 #J/(kg*K)
specific_heat_ins = 1600 #J/(kg*k)
base_resistivity_cond = 2.94 * (10**-7) #ohms*m
temp_coeff_resist_ins = (10**-3)
ref_temp = 23 #Celsius
ambient = 23
h=12
h_ins = 12
L = 1
I = 5
density_ins = 1500 #kg/m^3
#We are just going to let L be 1
alpha_ins = k_ins / (density_ins*specific_heat_ins)


R_therm_ax = 1/(k_cond *np.pi* r_in**2)
R_therm_rad = (np.log(r_out/r_in) / (2*L*k_ins*np.pi)) + (1/(h_ins*2*np.pi*L*r_out))
ratio = R_therm_ax / (R_therm_ax + R_therm_rad)

 #need to add this somehow cuz the primary thing that causes conductivity to change is Temp of LM




gamma = (2*k_ins/(density_cond*specific_heat_cond*r_in))*(dt/dr)
lamb = alpha_ins*(dt/(dr**2))
r = r_out - r_in
q = 4



#######   Making A
col = int((r/dr)+1)
row1 = np.zeros((col))
N= col - 2

row1[[0,1]] = [-gamma, gamma]

i = np.arange(0, N+2)
#order2 matrix
D2 = (np.diag(-2*np.ones(N+2)) + np.diag(np.ones(N+1), k=1)+ np.diag(np.ones(N+1), k=-1))
#order1 matrix
D1 = (np.diag(np.ones(N+1), k=1) + np.diag(-1*np.ones(N+1), k=-1))
circler = (.5*dr)/((r_in+(dr*i)))
scalar_matrix = np.diag(circler)
A = (D2 + scalar_matrix@D1)*lamb

A.shape[0]

col_zero = np.zeros((A.shape[0],1))

conv_factor = (2 * h * dt) / (density_ins * specific_heat_ins * dr) * (1 + (dr / (2 * r_out)))


bottom_row = np.zeros((col))
bottom_row[[-2,-1]] = [2 * lamb, -2 *
lamb - conv_factor]
A[0,:] = row1
A[-1,:] = bottom_row

print(A.shape)
#making second derivative matrix

#Making b

T = ambient * np.ones((col, 1))
b = np.zeros((N+2,1))
b[0,0]=q*dt
b[-1, 0] = ambient * conv_factor


steps = 1000000
Ts=np.zeros((steps,col))
the_shape=np.shape(Ts[1,:])

for i in range(steps):
  sigma_cond = 1 / (base_resistivity_cond*(1 + (temp_coeff_resist_ins*(T[0,0]-ref_temp))))
  joule_heating = (I**2)*(1/(sigma_cond*np.pi*(r_in**2)))
  b[0, 0] = (joule_heating * dt) / (density_cond * specific_heat_cond*np.pi * (r_in**2))
  T = T + (A @ T) + b
  Ts[i,:]=np.reshape(T,the_shape)

print("Final Core Temp (C):", T[0, 0])
print("Final Outer Temp (C):", T[-1, 0])

t=dt*np.arange(0,steps)
rs=dr*np.linspace(r_in*1000,r_out*1000,col)

import matplotlib as mpl
mpl.rcParams['lines.linewidth'] = 3.0
plt.rcParams['font.size'] = 12

plt.figure(1, figsize= (5,4))
plt.plot(t,Ts[:,-1], label = "Outer Surface, $T(r_{out})$", color = "crimson")
plt.plot(t,Ts[:,1], label = "Inner core, $T(R_{in}$", color = "orange")
plt.legend()

plt.xlabel("Time (s)")
plt.ylabel("Temperature ($^{\circ}$C)")
plt.grid(True, alpha = .3)
plt.tight_layout()
plt.savefig('time_1dheat.png', transparent=True)
