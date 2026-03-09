import numpy as np

temp = []
# file1 = open("fake_data.txt", "r")
with open("fake_data.txt", "r") as f:
    temp.append(f.read())

temp1 = temp[0].splitlines()

file = open("perfection.txt","w+")
circ_IloadNew = 0.0
dt = 5.e-12
Z0 = 0.19  # value used by Paul Ney (MIFTI)
C = 8.41e-9
L = 6.64e-9
L0 = 6.e-9  # paper says value is between 4-6 nH
Vopen = 0.0

dtclz = dt / (C * (L + (Z0 * dt)))
dtcl = dt / (C * L0)
bot = 1. + dtclz * dt + dtcl * dt
circ_IloadOld = 0.0
circ_IloadNew = 0.0
circ_IstackOld = 0.0
circ_VcOld = 0.0
for i in range(0,20000):
    dowrite = np.mod(i,1)
    if dowrite == 0:
        file.write(str(circ_IloadOld))
        file.write("\t")
        file.write(str(circ_IstackOld))
        file.write("\n")
    if i < 19999:
        Vopen = 1.e7
        ## backward Euler
        Vt = float(temp1[i+1])
        VcNew = (Vopen * (dt * dtclz) + Vt * (dtcl * dt) + circ_IstackOld * (dt / (C * (1. + (Z0 * dt ) / L))) \
            - circ_IloadOld * dt / C + circ_VcOld) / bot
        IstackNew = (dtclz*C)*(Vopen - VcNew) + circ_IstackOld/(1. + (Z0*dt)/L)
        IloadNew = dt*(VcNew - Vt)/L0 + circ_IloadOld
        ## Crank-Nicolson (add forward Euler contributions)
        Vt = float(temp1[i])
        VcNew = 0.5*VcNew + 0.5*(dt*(circ_IstackOld - circ_IloadOld)/C + circ_VcOld)
        IstackNew = 0.5*IstackNew + 0.5*(dt*(Vopen - circ_VcOld - Z0*circ_IstackOld)/L + circ_IstackOld)
        IloadNew = 0.5*IloadNew + 0.5*(dt*(circ_VcOld - Vt)/L0 + circ_IloadOld)
        ## Update Old values
        circ_IloadNew = IloadNew
        circ_IloadOld = circ_IloadNew
        circ_IstackOld = IstackNew
        circ_VcOld = VcNew
file.close()


