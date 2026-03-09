import numpy as np

w = 2 * np.pi * 5e-12 * (1/2e-7)
file2 = open("fake_data.txt","w+")


for i in range(20000):
    file2.write(str((1e6)*np.sin(w*i)))
    file2.write('\n')
file2.close() 
