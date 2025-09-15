
mesh_size = 8
per_src_inj_rate = 0.40
inj_rate = float(per_src_inj_rate/(mesh_size*mesh_size - 1))
flow_file = 'flows.txt'

with open(flow_file, 'w') as file:
	for src in range(mesh_size*mesh_size):
		for dest in range(mesh_size*mesh_size):
			if src != dest:
				file.write(f"{src} {dest} {inj_rate}\n")
