import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

alpha = np.pi/4                  # Arbitrary
wbar = 0                         # Eqn of state parameter
d_w = 0                          # Very nearly isotropic 

def equations(z, y):
    A, h, sigma, e2, om_im, om_k  = y
    
    A = (1 / (1+z)) * ((np.abs(1 - e2 * np.sin(alpha) * np.sin(alpha)) ** (1/2)) / (np.abs(1 - e2) ** (1/3))) 
    dAdz = ((A*A) * (np.abs(1-e2) ** (1/3)) * (np.abs(1 - e2 * np.sin(alpha) * np.sin(alpha)) ** (1/2))) / ((sigma + 1) * e2 * np.sin(alpha) * np.sin(alpha) + (2 - 3 * np.sin(alpha) * np.sin(alpha)) * sigma - 1)
    
    dhdz = dAdz * (-3 * h) * (sigma**2 + (om_k/3) + (1 + wbar) * (om_im/2)) / A
    dsigmadz = dAdz * ((3*sigma/2)*((wbar + 1)*om_im + sigma**2 + om_k - 1) + (d_w * om_im) + (1 + sigma) * (sigma * sigma - sigma + 1) + (2 - sigma) * (om_k - (1 + sigma) * (1 + sigma)) / 2) / A
    de2dz = dAdz * (6 * sigma * (1 - e2)) / A
    dom_imdz = dAdz * (om_im * (6*sigma**2 + 2*om_k - 3*(1 + wbar)*(1 - om_im))) / A
    dom_kdz = dAdz * (-2 * om_k * (1 + sigma - 3*sigma**2 - om_k - 3*(1 + wbar)*om_im/2)) / A
    
    return [dAdz, dhdz, dsigmadz, de2dz, dom_imdz, dom_kdz]

#z_span = (0.0, 0.4)                     # DE
z_span = (0.4, 3500)                    # MD
#z_span = (3500, 1.0e15)                 # RD
#z_span = (3500, 1.0e26)		 	 # Beyond RD

z_eval = np.linspace(z_span[0], z_span[1], 500)
y0 = [1.0, 0.7, 0.001, 0.001, 0.3, 0.0001]
solution = solve_ivp(equations, z_span, y0, t_eval=z_eval)

z_vals = solution.t
#plot_quantity = (5.478e-93) * (solution.y[3] - 4.5231e+41)
plot_quantity = solution.y[3]

plt.figure(figsize=(8, 6))
plt.plot(z_vals, plot_quantity)
plt.xlabel('z')
plt.ylabel(r'$e^2$')
#plt.xlim(0.4, 1.0e2)
plt.grid(True)
plt.savefig('Eccentricity evolution_MD.png')

#Interpolation
#print("-" * 40)
#while True:
    #user_input = input(f"Enter a value for z (Range {z_span[0]} - {z_span[1]}) or 'q' to quit: ").strip()
    
    #if user_input.lower() == 'q':
        #print("Exiting query loop...")
        #break
        
    #if not user_input:
        #continue
        
    #try:
        #user_z = float(user_input)
        #if z_span[0] <= user_z <= z_span[1]:
            #interp_val = np.interp(user_z, z_vals, plot_quantity)				#Gives the interpolated value of "plot_quantity"
            #print(f"\n{'·' * 20}")
            #print(f"z = {user_z:.2f}")
            #print(f"Eccentricity = {interp_val:.4e}")
            #print(f"{'·' * 20}\n")
        #else:
            #print(f" >> Error: {user_z} is out of bounds. Try again.")
            
    #except ValueError:
        #print(f" >> Error: '{user_input}' is not a number. Try again.")
        
#print("-" * 40 + "\n")
