import re
import sys

import numpy as np
import argparse

import warnings
from Bio import BiopythonWarning

warnings.simplefilter('ignore', BiopythonWarning)
from pathlib import Path

from pymembrane.structure.cg_particle import CGProtein
from pymembrane.parameters.thylakoid.protein_default import prepare_thylakoid_protein_default
from pymembrane.structure.membrane import Membrane, MonteCarloMembrane
from pymembrane.parameters.thylakoid.plants.forcefields.ff_atomclash import forcefield_atomclash

monitoring_dict = {}
# Initialize the argument parser
parser = argparse.ArgumentParser(description='Simulate thylakoid membrane protein packing.')

# Add arguments
parser.add_argument('--outputdir', type=Path, help='Output directory path')
parser.add_argument('--membrane_file', type=Path, help='Membrane file path')
parser.add_argument('--cytb6f_percentage', type=float, help='Percentage of cytb6f protein')

# Parse the arguments
args = parser.parse_args()

# Access the arguments
outputdir = args.outputdir
membrane_file = args.membrane_file
cytb6f_percentage = args.cytb6f_percentage

outputdir.mkdir(exist_ok=True, parents=True)

path_annealing = outputdir / (membrane_file.stem + '_annealing.npz')
path_membrane = outputdir / membrane_file.name
path_monitoring = outputdir / (membrane_file.stem + '_monitoring.npz')


# prepare thylakoid protein
atomic_lhcii = prepare_thylakoid_protein_default('plant', 'lhcii')  #, load_protein_only=True)
atomic_c2s2m2 = prepare_thylakoid_protein_default('plant', 'c2s2m2')  #, load_protein_only=True)
atomic_c2s2 = prepare_thylakoid_protein_default('plant', 'c2s2')  #, load_protein_only=True)
atomic_cytb6f = prepare_thylakoid_protein_default('plant', 'cytb6f')  #, load_protein_only=True)
atomic_c2 = prepare_thylakoid_protein_default('plant', 'c2')  #, load_protein_only=True)
# Make statis proteins
atomic_lhcii.dict_data['MONTECARLO_TRANSLATE'] = False
atomic_c2s2m2.dict_data['MONTECARLO_TRANSLATE'] = False
atomic_c2s2.dict_data['MONTECARLO_TRANSLATE'] = False
atomic_cytb6f.dict_data['MONTECARLO_TRANSLATE'] = False
atomic_c2.dict_data['MONTECARLO_TRANSLATE'] = False


# the protein names you are interested in while calculating the g(r) and nndf
def prepare_cgpart_by_type(type, loc, R2_orient):
    if type == 'lhcii_a':
        cg_prot = CGProtein(atomic_lhcii, name=f'lhcii_a')
    elif type == 'cytb6f_a':
        cg_prot = CGProtein(atomic_cytb6f, name=f'cytb6f_a')
    elif type == 'c2s2m2_a':
        cg_prot = CGProtein(atomic_c2s2m2, name=f'c2s2m2_a')
    elif type == 'c2_a':
        cg_prot = CGProtein(atomic_c2, name=f'c2_a')
    elif type == 'c2s2_a':
        cg_prot = CGProtein(atomic_c2s2, name=f'c2s2_a')
    else:
        raise ValueError(f'Type {type} not found in list (lhcii, cytb6f, c2s2m2, c2, c2s2)')
    cg_prot.rotate_by_matrix(R2_orient)
    cg_prot.translate([loc[0], loc[1], 0])
    return cg_prot


def single_annealing_loop(membrane, temp_range, r_range, n_anneal, phi_range, path_save):
    index_temp = 0
    loops_done = 0
    while index_temp < (len(temp_range) - 1) and loops_done < (len(temp_range) - 1) + 10:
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
        print(f'Acceptance Swapping: {membrane.dict_storage["list_acceptance_rot"][-3:]}', flush=True)

        np.savez(str(path_save), **membrane.dict_storage)

        if max_energy > max_clash:
            if max_energy / 3 > temp_range[0]:
                index_temp = 0
            else:
                index_temp = np.max(np.where(temp_range > (max_energy / 3)))
        else:
            index_temp += 1
        loops_done += 1

membrane_dict = np.load(membrane_file, allow_pickle=True)
# Desired percentage of cytb6f
# total_proteins = len(membrane_dict['list_protein_type'])
# desired_cytb6f_count = max(1, int(total_proteins * cytb6f_percentage))
# monitoring_dict[membrane_file.stem] = {'desired_cytb6f_count':desired_cytb6f_count,
#                                        'total_proteins': total_proteins}
#
# # Replace all current cytb6f with either c2s2 or c2s2m2
# list_protein_type = membrane_dict['list_protein_type']
# for i in range(total_proteins):
#     if list_protein_type[i] == 'cytb6f':
#         list_protein_type[i] = np.random.choice(['c2s2', 'c2s2m2'])
#
# # Randomly select indices to convert to cytb6f
# selected_indices = np.random.choice(range(total_proteins), desired_cytb6f_count, replace=False)
# for i in selected_indices:
#     list_protein_type[i] = 'cytb6f'


# Desired percentage of cytb6f
ratio_c2s2m2 = 0.6
ratio_c2s2 = 0.3
ratio_c2 = 0.1
total_proteins = len(membrane_dict['list_protein_type'])
desired_cytb6f_count = max(1, int(total_proteins * cytb6f_percentage))
total_psii = total_proteins - desired_cytb6f_count
desired_c2s2m2_count = int(np.round(total_psii*ratio_c2s2m2))
desired_c2s2_count = int(np.min([total_psii-desired_c2s2m2_count,
                             np.round(total_psii*ratio_c2s2)]))
desired_c2_count = int(np.max([0,
                               total_psii - desired_c2s2m2_count - desired_c2s2_count]))
monitoring_dict[membrane_file.stem] = {'desired_cytb6f_count':desired_cytb6f_count,
                                       'total_proteins': total_proteins}

# Randomly select indices to convert to cytb6f
set_indices = set(range(total_proteins))
selected_indices_cytb6f = np.random.choice(list(set_indices), desired_cytb6f_count, replace=False)
set_indices = set_indices - set(selected_indices_cytb6f)
selected_indices_c2s2m2 = np.random.choice(list(set_indices), desired_c2s2m2_count, replace=False)
set_indices = set_indices - set(selected_indices_c2s2m2)
selected_indices_c2s2 = np.random.choice(list(set_indices), desired_c2s2_count, replace=False)
selected_indices_c2 = list(set_indices - set(selected_indices_c2s2))

# total_proteins = len(membrane_dict['list_protein_type'])
# desired_cytb6f_count = max(1, int(total_proteins * cytb6f_percentage))

list_protein_type = []
for index in range(total_proteins):
    if index in selected_indices_cytb6f:
        prot_type = 'cytb6f_a'
    elif index in selected_indices_c2s2m2:
        prot_type = 'c2s2m2_a'
    elif index in selected_indices_c2s2:
        prot_type = 'c2s2_a'
    elif index in selected_indices_c2:
        prot_type = 'c2_a'
    else:
        print(f'ERROR {index} not in range(total_proteins)')
    list_protein_type.append(prot_type)

list_cgpart = [prepare_cgpart_by_type(type, location, R2_orient)
               for (type, location, R2_orient)
               in zip(list_protein_type,#membrane_dict['list_protein_type'],
                      membrane_dict['list_pos'],
                      membrane_dict['list_R2_orient'])]

membrane_number = re.search(r'WDS_(\d+)Results', str(membrane_file))
boundary = membrane_file.parent / f"WDS_{membrane_number.group(1)}.tifFinalResults.txt"

## swapping lines
swapping_dict = {'c2s2m2_a': ['cytb6f_a', 'c2s2_a', 'c2_a'],
                 'c2s2_a': ['c2_a','cythb6f_a'],
                 'c2_a':['cytb6f_a']
                 }

# Create a membrane
dict_mc_param = {'kBT': 200000, 'r_max': 200, 'phi_max': 120}
membrane = MonteCarloMembrane(list_proteins=list_cgpart,
                              membrane_size=3500,
                              dict_mc_param=dict_mc_param,
                              boundary=boundary,
                              function_forcefield=forcefield_atomclash,
                              check_memebrane_clash=False,
                              swapping_dict=swapping_dict,
                              verbose=True
                              )

# temp_range = np.array([400000, 200000, 100000, 50000, 25000, 12500, 6250, 3000])
# r_range = [50, 40, 20, 20, 15, 15, 10, 5]
# phi_range = np.deg2rad([40, 30, 20, 15, 10, 5, 5, 5])
# n_anneal = 20


temp_range = np.array([50000, 25000, 12500, 6250, 3000])
r_range = [20, 15, 15, 10, 5]
phi_range = np.deg2rad([40, 30, 20, 15, 10,])
n_anneal = 5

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
         list_protein_area=membrane_dict['list_protein_area'],
         membrane_size=3500, U_tot=membrane.dict_storage['list_u_tot']
         )
np.savez(path_monitoring, **monitoring_dict)
