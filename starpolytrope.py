import matplotlib.pyplot as plt
import numpy as np
import ctypes

Gamma = np.float64(4/3)
K = ctypes.c_double(5e-8)
Nshells = np.int64(1e4)

rho = np.zeros(Nshells+1, dtype=np.float64)
P = np.zeros(Nshells+1, dtype=np.float64)
T = np.zeros(Nshells+1, dtype=np.float64)


lib = ctypes.CDLL("/home/marek-nedoma/cprojects/starpolytrope.so")

lib.getsph.argtypes = [ctypes.c_double, ctypes.POINTER(ctypes.c_double), ctypes.c_size_t, ctypes.POINTER(ctypes.c_double) * 3]
lib.getsph.restype = None

K1 = ctypes.pointer(K)
dens = rho.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
press = P.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
temp = T.ctypes.data_as(ctypes.POINTER(ctypes.c_double))



allarray = (ctypes.POINTER(ctypes.c_double) * 3)(dens, press, temp)

lib.getsph(Gamma, K1, Nshells, allarray)

R = np.linspace(1, 0, Nshells + 1, endpoint=True)

fig, ax = plt.subplots(3, 1, sharex=True, figsize=(8, 5))

ax[0].plot(R, rho, color="#ff0000")
ax[1].plot(R, P, color="#48ff00")
ax[2].plot(R, T, color="#00f7ff")

ax[0].set_ylim(0, int(1e5))
ax[1].set_ylim(0, int(1.5e16))
ax[2].set_ylim(0, int(1.5e7))

ax[0].set_ylabel(r'$\rho$ [kg m$^{-3}$]')
ax[1].set_ylabel(r'$P$ [N m$^{-2}$]')
ax[2].set_ylabel(r'$T$ [K]')


ax[2].set_xlabel(r'Distance from centre in $R_{S}$')

fig.suptitle(r'Density, pressure and temperature for polytropic index 3.0 ($\gamma$ = 4/3)')

plt.tight_layout()
plt.savefig("/home/marek-nedoma/random_graphs/polytrope4.png")

plt.show()

print(K)