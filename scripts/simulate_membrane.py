import sys
import numpy as np
from pathlib import Path
from pymembrane.structure.cg_particle import CGProtein
from pymembrane.parameters.thylakoid.plants.forcefields.ff_atomclash import forcefield_atomclash
from pymembrane.structure.membrane import MonteCarloMembrane
from pymembrane.parameters.thylakoid.protein_default import prepare_thylakoid_protein_default

import warnings
from Bio import BiopythonWarning

warnings.simplefilter('ignore', BiopythonWarning)

# mem_id = sys.argv[-1]
# # Check if the number of arguments provided is correct
# if len(sys.argv) != 2:
#     print("Usage: python scratch_xxx_xxx.py <id>")
#     sys.exit(1)
mem_id = 0
# Testing Area Construction
atomic_lhcii = prepare_thylakoid_protein_default('plant', 'lhcii')
atomic_c2s2m2 = prepare_thylakoid_protein_default('plant', 'c2s2m2')
atomic_c2s2 = prepare_thylakoid_protein_default('plant', 'c2s2')
atomic_cytb6f = prepare_thylakoid_protein_default('plant', 'cytb6f')
atomic_c2 = prepare_thylakoid_protein_default('plant', 'c2')
# dict_atomic_by_type = {'lhcii' : atomic_lhcii, 'c2s2m2':atomic_c2s2m2, 'c2s2':atomic_c2s2, 'cytb6f':atomic_cytb6f,
#                        'c2': atomic_c2}

# Membrane Parameters (C2S2M2)
# ---------------------------------
membrane_size = 120.0*10   # Units: Angstrom
f_ratio = (membrane_size/10)**2/350**2
n_c2s2m2 = np.floor(171 * f_ratio)
n_c2s2 = 0
n_lhcii = np.floor(355 * f_ratio)
n_cytb6f = np.floor(39 * f_ratio)
protein_area = (n_c2s2m2*atomic_c2s2m2.area
                + n_c2s2*atomic_c2s2.area
                + n_lhcii*atomic_lhcii.area
                + n_cytb6f*atomic_cytb6f.area)/10**2
fraction_protein = protein_area/((membrane_size/10)**2)

print(f'Membrane Simulation: {membrane_size / 10} nm x {membrane_size / 10} nm')
print(f'-------------------------------------------')
print(f'C2S2M2: {n_c2s2m2}')
print(f'C2S2: {n_c2s2}')
print(f'LHCII: {n_lhcii}')
print(f'Cytb6f: {n_cytb6f}')
print(f'Protein Area: {protein_area}')
print(f'Fraction Protein: {fraction_protein}')


# Save Data File
# --------------
path_dir = Path(__file__).parent.resolve()
save_path = path_dir / 'scratch_350nm_c2s2m2'
save_path.mkdir(parents=True, exist_ok=True)

file_annealing = f'c2s2m2_{membrane_size}_annealing_{mem_id}.npz'
path_annealing = save_path.joinpath(file_annealing)

file_membrane = f'c2s2m2_{membrane_size}_membrane_{mem_id}.npz'
path_membrane = save_path.joinpath(file_membrane)

# Intialize Membrane
def prepare_cgpart_by_type_random(prot_type, membrane_size):
    if prot_type == 'lhcii':
        cg_prot = CGProtein(atomic_lhcii, name=f'lhcii')
    elif prot_type == 'cytb6f':
        cg_prot = CGProtein(atomic_cytb6f, name=f'cytb6f')
    elif prot_type == 'c2s2m2':
        cg_prot = CGProtein(atomic_c2s2m2, name=f'c2s2m2')
    elif prot_type == 'c2s2':
        cg_prot = CGProtein(atomic_c2s2, name=f'c2s2')
    else:
        raise ValueError(f'Type {prot_type} not found in list (lhcii, cytb6f, c2s2m2)')

    angle = np.random.uniform(0, 2 * np.pi)
    loc_x = np.random.uniform(-0.85 * membrane_size / 2, 0.85 * membrane_size / 2)
    loc_y = np.random.uniform(-0.85 * membrane_size / 2, 0.85 * membrane_size / 2)
    cg_prot.rotate_by_axis(angle)
    cg_prot.translate([loc_x, loc_y, 0])
    return cg_prot


list_c2s2m2 = [prepare_cgpart_by_type_random('c2s2m2', membrane_size) for index in np.arange(n_c2s2m2)]
list_c2s2 = [prepare_cgpart_by_type_random('c2s2', membrane_size) for index in np.arange(n_c2s2)]
list_lhcii = [prepare_cgpart_by_type_random('lhcii', membrane_size) for index in np.arange(n_lhcii)]
list_cytb6f = [prepare_cgpart_by_type_random('cytb6f', membrane_size) for index in np.arange(n_cytb6f)]
list_cgpart = list_c2s2m2 + list_c2s2 + list_lhcii + list_cytb6f

dict_mc_param = {'kBT': 200000, 'r_max': 200, 'phi_max': 120}
membrane = MonteCarloMembrane(list_proteins=(list_c2s2m2 + list_c2s2 + list_lhcii + list_cytb6f),
                              membrane_size=membrane_size,
                              dict_mc_param=dict_mc_param,
                              boundary='square',
                              function_forcefield=forcefield_atomclash)


def single_annealing_loop(membrane, temp_range, r_range, n_anneal, phi_range, path_save):
    index_temp = 0
    while index_temp < (len(temp_range) - 1):
        membrane.simulated_annealing(temp_range[index_temp],
                                     temp_range[index_temp + 1],
                                     r_range[index_temp],
                                     r_range[index_temp + 1],
                                     phi_range[index_temp],
                                     n_anneal, 1, 1000,
                                     mixing=False,
                                     decay_type='linear')
        if index_temp >= 3:
            max_clash = temp_range[index_temp - 3]
        else:
            max_clash = np.inf

        max_energy = np.max(membrane._U2_interaction)
        print('-----------------------------------')
        print(f'Temperature Range: {temp_range[index_temp], temp_range[index_temp + 1]}', flush=True)
        print(f'Max Energy: {max_energy} [allowed: {max_clash}]', flush=True)
        print(f'Total Energy: {membrane.total_potential}', flush=True)
        print(f'Acceptance Trans: {membrane.dict_storage["list_acceptance_trans"][-3:]}', flush=True)
        print(f'Acceptance Rot: {membrane.dict_storage["list_acceptance_rot"][-3:]}', flush=True)

        np.savez(str(path_save), **membrane.dict_storage)

        if max_energy > max_clash:
            if max_energy / 3 > temp_range[0]:
                index_temp = 0
            else:
                index_temp = np.max(np.where(temp_range > (max_energy / 3)))
        else:
            index_temp += 1


temp_range = np.array([400000, 200000, 100000, 50000, 25000, 12500, 6250, 3000])
r_range = [50, 40, 20, 20, 15, 15, 10, 5]
phi_range = np.deg2rad([40, 30, 20, 15, 10, 5, 5, 5])
n_anneal = 20

single_annealing_loop(membrane, temp_range, r_range, n_anneal, phi_range, path_save=str(path_annealing))

membrane.simulated_annealing(5000, 0.1, 5, 0.5, 10,
                             20, 1, 1000,
                             mixing=False, decay_type='exp')

# Save Data For Analysis
np.savez(str(path_annealing), **membrane.dict_storage)
np.savez(str(path_membrane),
         list_pos=[cgpart.location for cgpart in membrane.list_proteins],
         list_R2_orient=[cgpart.R2_orient for cgpart in membrane.list_proteins],
         list_protein_type=[cgpart.type for cgpart in membrane.list_proteins],
         membrane_size=membrane_size, U_tot=membrane.dict_storage['list_u_tot']
         )
