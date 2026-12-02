
import numpy as np
import pylab as plt

x = np.arange(0.0,1.5,1e-3)

kt = 1.0
P = 0.5

par = 100

y1 = -np.log(np.exp(-par*x)+np.exp(-par*kt))/par
y2 = np.log(np.exp(par*x)+np.exp(par*P))/par

y3 = -np.log(np.exp(-par*x)+np.exp(-par*kt))/par
y3 = np.log(np.exp(par*y3)+np.exp(par*P))/par


plt.figure()
plt.plot(x,y1)
plt.plot(x,y2)
plt.plot(x,y3)
plt.grid()
plt.show()