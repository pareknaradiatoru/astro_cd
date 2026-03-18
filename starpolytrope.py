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

R = np.linspace(0, 1, Nshells + 1, endpoint=True)

fig, ax = plt.subplots(3, 1)

ax[0].plot(R, rho)
ax[1].plot(R, P)
ax[2].plot(R, T)

plt.show()

print(K, rho, P, T)