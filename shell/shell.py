import numpy as np








### Meteoroid Impact depth formula:

#t = projectile penetration depth [cm]
#m_p = mass projectile (g)
masses = np.array([1.35e-5, 1.025e-4, 6.645e-4, 4.031e-3])
#v_p = impact velocity [km/s]
v_p = 40 
#rho_p = projectile density [g/cm^3]
rho_p = 2.5
#k = cnst (mateiral)

def impact_depth(m_p,v_p,rho_p):
    K = 0.7 #from the reader
    return K * m_p**(0.352) * v_p**(0.875) * rho_p**(0.167)


results = impact_depth(masses, v_p, rho_p)
print(results)