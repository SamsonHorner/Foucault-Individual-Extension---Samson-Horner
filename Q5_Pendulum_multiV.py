#
"""
A sample program to solve the system of equations

dx/dt  = vx
dvx/dt = -goL*x-gamma*vx*vx
dy/dt  = vy
dvy/dt = -goL*y-gamma*vy*vy

@author: Bernard
"""
import math

from matplotlib.ticker import AutoMinorLocator, FormatStrFormatter, MultipleLocator
import numpy as np
import ODE_RK4 
import matplotlib.pyplot as plt

# Some
g = 9.81
L = 67        # L is the length of the pendulum
R = 0.09
gamma = 0.25*math.pi*R**2     # friction parameter
conditions = [([3,0,0, 0], "x_0 = 3", "black","green"), ([5,0,0,0], "x_0 = 5", "orange","blue")] # the initial conditions [x0,vx0,y0,vy0]
dt = 0.1
fig_dt = 0.2
t0 = 0
t_end = 36000
m = 28
omega = 7.2921159e-5
Re = 6.371e6
sigma = math.radians(41.15)

#####################################################
# The function describing the right and side of the equation
# dV/dt = F(t,V)
# where V is a vector containing the current position (x,y) and corresponding
# speeds (vx,vy)of the pendulum in the order (x, vx, y, vy)
# It returns the right hand side of teh equation
####################################################
def F(t,V):
    eq = np.array([0,0,0,0], dtype=float)
    x  = V[0]
    vx = V[1]
    y  = V[2]
    vy = V[3]
    z = -math.sqrt(L*L-x*x-y*y)
    vz = (x*vx+y*vy)/math.sqrt(L*L-x*x-y*y)
    Eqx = 2*omega*math.cos(sigma)*vy+omega*omega*Re*math.cos(sigma)*math.sin(sigma)-gamma/m*abs(vx)*vx
    Eqy = -2*omega*math.sin(sigma)*vz-2*omega*math.cos(sigma)*vx-gamma/m*abs(vy)*vy
    Eqz = 2*omega*math.sin(sigma)*vy-g-gamma/m*math.fabs(vz)*vz
    eq[0] = vx
    eq[1] = 1/(L*L+x*x+y*y)*(Eqx*(L*L+y*y-x*x)-2*Eqy*x*y-Eqz*x*z+x/(z*z)*((vx*y-vy*x)*(vx*y-vy*x)-L*L*(vx*vx+vy*vy)))
    eq[2] = vy
    eq[3] = 1/(L*L+x*x+y*y)*(Eqy*(L*L+x*x-y*y)-2*Eqx*x*y-Eqz*y*z+y/(z*z)*((vx*y-vy*x)*(vx*y-vy*x)-L*L*(vx*vx+vy*vy)))
    
    return eq

if __name__ == "__main__":

  # This is the line that performs the integration of the equation
  # F : the right hand side of the equation
  # V0: the intial condition (x0,vx0,y0,vy0)
  # t0 : the initial time, usuaully 0
  # t_end : when to stop the integration
  # dt : the integration time step.
  # fig_dt : the time intervals between data output for figures.
  # The values returned:
  # t_list : the time values at which data for a graph has been saved
  # V_list : the values saved for graphics: as a list off [x, vx, y, vy ]   
  def get_amplitude_curve(initial_V):
      
    t_list, V_list =  ODE_RK4.runge_kutta_2nd_order_system(F, initial_V, t0, t_end, dt, fig_dt)
  
  # The code below gerenartes a number of graphs

    x_list = [val[0] for val in V_list]
  # Plot x[t]
  #plt.plot(t_list, x_list)
  #plt.xlabel("t", fontsize=20)
  #plt.ylabel("x(t)", fontsize=20)
  #plt.tight_layout(rect=[0.02, 0, 0.98, 1], pad=0.5)
  #plt.savefig("x_of_t.pdf") # save the graph as a pdf file
  #plt.show()

  # Plot min val of x
  #min_list, max_list = ODE_RK4.get_min_max(t_list, x_list)
  #t_list_min = [val[0] for val in min_list]
  #v_list_min = [val[1] for val in min_list]
  #plt.plot(t_list_min, v_list_min)
  #plt.xlabel("t", fontsize=20)
  #plt.ylabel("min(x(t))", fontsize=20)
  #plt.tight_layout(rect=[0.02, 0, 0.98, 1], pad=0.5)
  #plt.show()

  # Plot max val of x
  #t_list_max = [val[0] for val in max_list]
  #v_list_max = [val[1] for val in max_list]
  #plt.plot(t_list_max, v_list_max)
  #plt.xlabel("t", fontsize=20)
  #plt.ylabel("max(x(t))", fontsize=20)
  #plt.tight_layout(rect=[0.02, 0, 0.98, 1], pad=0.5)
  #plt.show()

  # Plot min and max on the same figure
  #plt.plot(t_list_min, v_list_min, label="min")
  #plt.plot(t_list_max, v_list_max, label = "max")
  #plt.legend()
  #plt.xlabel("t", fontsize=20)
  #plt.ylabel("x", fontsize=20)
  #plt.tight_layout(rect=[0.02, 0, 0.98, 1], pad=0.5)
  #plt.show()

  # Plot x,y trajectory
    y_list = [val[2] for val in V_list]
  #plt.plot(x_list, y_list)
  #plt.xlabel("x", fontsize=20)
  #plt.ylabel("y", fontsize=20)
  #plt.axis('equal')
  #plt.tight_layout(rect=[0.02, 0, 0.98, 1], pad=0.5)
  #plt.show()

  # Print the average value of a period of oscillation
  #print("T=",ODE_RK4.period(t_list_min))
  
  
  
    r_min_list,r_max_list = ODE_RK4.get_Radial_min_max(t_list,x_list,y_list)
    maxAmplitudes = [val[3] for val in r_max_list]
    t_maxAmp = [val[0] for val in r_max_list]
    bottom_line,top_line = ODE_RK4.get_min_max(t_maxAmp, maxAmplitudes)   #To get just the top line as there's a zigzag which was creating a thick line over large t_end
    t_hours = [val[0] / 3600 for val in top_line] # Use this tip line (higher points of zigzag)
    amp_max = [val[1] for val in top_line]
    return t_hours, amp_max

  for V_init, label_name, line_color, cutoff_colour in conditions:
    t_hours,amp_max = get_amplitude_curve(V_init)
    # Define cutoff
    ampInitial = amp_max[0]
    ampCutoff1 = 0.9*ampInitial
    ampCutoff2 = 0.75*ampInitial
    ampCutoff3 = 0.5*ampInitial
    cutoffs = [ampCutoff1,ampCutoff2,ampCutoff3]
  
    t1, t2, t3 = None, None, None
    
    for t, r in zip(t_hours, amp_max):
          if r <= cutoffs[0]:
              print(f"10% Amplitude is lost at (t = {t:.2f}, A = {r:.3f})")
              t1 = t
              break

    for t, r in zip(t_hours, amp_max):
        if r <= cutoffs[1]:
            print(f"25% Amplitude is lost at (t = {t:.2f}, A = {r:.3f})")
            t2 = t
            break

    for t, r in zip(t_hours, amp_max):
       if r <= cutoffs[2]:
            print(f"50% Amplitude is lost at (t = {t:.2f}, A = {r:.3f})")
            t3 = t
            break
  
    plt.plot(t_hours, amp_max, color=line_color, label=label_name)
    plt.xlabel("t (h)", fontsize=20)
    plt.ylabel("Max Amplitude", fontsize=20)
    plt.tight_layout(rect=[0.02, 0, 0.98, 1], pad=0.5)
  
    x_left, _ = plt.xlim()
    y_bottom, _ = plt.ylim()
  
    #plt.axhline(ampCutoff1, color='red', linestyle='--', label='10% Amp Loss')
    plt.axhline(ampCutoff2, color=cutoff_colour, linestyle='--', label='25% Amp Loss')
    #plt.axhline(ampCutoff3, color='blue', linestyle='--', label='50% Amp Loss')
  
  
  plt.xlim(left=x_left)
  plt.ylim(bottom=y_bottom)
  
  plt.legend(loc = 'upper right')
  
  ax = plt.gca()

  ax.xaxis.set_major_locator(MultipleLocator(1))     # X-axis numbers every 1 hour (0, 1, 2, 3...)
  ax.yaxis.set_major_locator(MultipleLocator(0.25))

  
  plt.savefig("Q6_How_Long_Oscillate.pdf") # save the graph as a pdf file
  plt.show()