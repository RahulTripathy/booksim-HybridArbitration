import numpy as np
import sys
import time

start_time = time.time()

flow_path = 'flows.txt'
mesh_size = 8
ports = 5
buff = 6

# Read the trace file line by line
input_file = open(flow_path , 'r')
flows = input_file.readlines()
flow_num = 1
flow_path = np.empty((len(flows),2*mesh_size - 1), dtype=tuple)
hops = np.zeros(len(flows))
inj_rate = np.zeros(len(flows), dtype=float)

# Parse through the trace file flow by flow to get the flow paths
for flow in flows:

	k = 0
	l = 0
	# Get the src and dest pair split by a space
	src_dest_pairs = flow.split(' ')

	# Convert router number to coordinate system by taking the remainder and quotient of src/dest with mesh size
	src_x_coords = int(src_dest_pairs[0]) % mesh_size
	src_y_coords = int(src_dest_pairs[0]) // mesh_size
	dest_x_coords = int(src_dest_pairs[1]) % mesh_size
	dest_y_coords = int(src_dest_pairs[1]) // mesh_size

	# Traverse the x coords between src/dest first keeping y_src constant
	if src_x_coords < dest_x_coords:
	# East output (0)
		x_routers = list(range(src_x_coords + mesh_size*src_y_coords, dest_x_coords + mesh_size*src_y_coords))
		for router in x_routers:
			k = k + 1
			flow_path[flow_num-1,k-1] = (router, 0)
		
	else:
	# West output (1)
		x_routers = list(range(dest_x_coords + mesh_size*src_y_coords + 1, src_x_coords + mesh_size*src_y_coords + 1))
		for router in x_routers:
			flow_path[flow_num-1,len(x_routers)-k-1] = (router, 1)
			k = k + 1
	
	# Traverse the y coords between src/dest next keeping x_dest constant
	if src_y_coords < dest_y_coords:
		# South output (2)
		y_routers = list(range(src_y_coords, dest_y_coords))
		y_routers  = [dest_x_coords + mesh_size*element for element in y_routers]
		for router in y_routers:
			l = l + 1
			flow_path[flow_num-1,k+l-1] = (router, 2)

	else:
		# North output (3)
		y_routers = list(range(dest_y_coords + 1, src_y_coords + 1))
		y_routers  = [dest_x_coords + mesh_size*element for element in y_routers]
		for router in y_routers:
			flow_path[flow_num-1,len(y_routers)-l+k-1] = (router, 3)
			l = l + 1

	# In output (4)
	self_sink = (int(src_dest_pairs[1]))
	flow_path[flow_num-1,k+l] = (self_sink, 4)

	hops[flow_num - 1] = abs(src_x_coords - dest_x_coords) + abs(src_y_coords - dest_y_coords) + 1
	flow_num = flow_num + 1

# Zero-load Latency
latency = np.zeros(len(flows), dtype=float)
for q in range(len(flows)):
	latency[q] = 2 + 5*hops[q]	

# Get the injection rate per src-dest pair
flow_num = 1
for flow in flows:

	src_dest_pairs = flow.split(' ')
	inj_rate[flow_num-1] = src_dest_pairs[2]
	flow_num = flow_num + 1

# Get the injection rate of all contentions in a flow
conts = np.zeros((len(flows),2*mesh_size - 1), dtype = tuple)
cont_ports = set()
# Iterate through each path in the flow 
for i in range(len(flows)):
	
	conts_done = [i]
	for j in range(2*mesh_size - 1):

		# Searching for common router-ports in all flows
		search_tuple = flow_path[i][j]
		if search_tuple != None:

			# Iterating through other flows
			for m in range(len(flows)):
				for n in range(2*mesh_size - 1):
					if (search_tuple == flow_path[m][n] and m not in conts_done):
						cont_ports.add(flow_path[m][n]) 
						conts_done.append(m)
	
# Total injection rates that needs to be arbitrated at a particular port		 
inj_conts = np.zeros((len(cont_ports),ports), dtype=float)
router_port_count = 0
for router_port in cont_ports:
	for o in range(len(flows)):
		for p in range(2*mesh_size - 1):

			if flow_path[o][p] == router_port:
				if p == 0:
					inj_conts[router_port_count][4] = inj_rate[o]
				else:
					arrival_direction = flow_path[o][p-1]
					if (arrival_direction != None):
						inj_conts[router_port_count][arrival_direction[1]] = inj_conts[router_port_count][arrival_direction[1]] + inj_rate[o]
	router_port_count = router_port_count + 1

# Extra waiting time for each port through arbitration
t = 1
router_port_waiting_time = np.zeros((len(cont_ports),ports), dtype=float)
inj_cont_iter = 0
for inj_cont in inj_conts:
	t_cap = np.ones(ports, dtype=float)
	R_j = np.zeros(ports, dtype=float)
	inj_rho = 0
	rho_sum = 0
	inj_delta_t = 0
	n_sum = 0
	inter_sum = 0
	for inj_j in inj_cont:
		inter_sum = inter_sum + (1 - inj_j)*inj_j*t*t
		rho_sum = rho_sum + min(1, t*inj_j)
	inj_j_iter = 0
	for inj_j in inj_cont:
		if inj_j != 0:
			t_cap[inj_j_iter] = t + t*min(1,inj_j*t)*(rho_sum - min(1,t*inj_j))
			n_sum = n_sum + (inj_j*inter_sum/(1 - min(0.999,rho_sum)) - t*inj_j*inj_j)/2
			inj_delta_t = inj_delta_t + inj_j*(t_cap[inj_j_iter] - t)
			inj_rho = inj_j/(1 - inj_j*t_cap[inj_j_iter])
		inj_j_iter = inj_j_iter + 1
	R = (n_sum - inj_delta_t)/inj_rho
	inj_j_iter = 0
	for inj_j in inj_cont:
		if R < 0:
			W = (buff - 1)*(ports - 1)
		else:
			W = min((buff - 1)*(ports - 1), R/(1 - min(0.999,inj_j*t_cap[inj_j_iter])) + t_cap[inj_j_iter] - t)
		#if inj_j < :
		#t_cap[inj_j_iter] = t
		#W = R/(1 - inj_j*t_cap[inj_j_iter]) + t_cap[inj_j_iter] - t
		#else:
		#	W = 999
		router_port_waiting_time[inj_cont_iter,inj_j_iter] = W
		inj_j_iter = inj_j_iter + 1
	inj_cont_iter = inj_cont_iter + 1



# Adding extra latency per port from arbitration
cont_port_count = 0
for cont_port in cont_ports:
	for s in range(len(flows)):
		for u in range(2*mesh_size - 1):
			
			if flow_path[s][u] == cont_port:
				if u == 0:
					latency[s] = latency[s] + router_port_waiting_time[cont_port_count, 4]
				else:
					cont_port_in_port = flow_path[s][u-1]
					latency[s] = latency[s] + router_port_waiting_time[cont_port_count, cont_port_in_port[1]]
	cont_port_count = cont_port_count + 1

print('The average latency of all packets in the system is ' + str(np.mean(latency)) + ' cycles')
end_time = time.time()
print('Total run time ' + str(end_time - start_time) + 's')
