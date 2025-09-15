import numpy as np
import math
import os
import shutil


src = 0
dest = 1
num_packets = 1000

trace = np.array([[0,0,0]])
timestamp = 1

for packet_idx in range (0, num_packets):
    trace = np.append(trace, [[src, dest, timestamp]], axis = 0)
    timestamp = timestamp + 1


filename = 'trace_file.txt'
trace = np.delete(trace, 0, 0)
np.savetxt(filename, trace, fmt='%i')
