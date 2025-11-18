import re
import numpy as np
from pathlib import Path
import warnings
from Bio import BiopythonWarning

warnings.simplefilter('ignore', BiopythonWarning)

from pymembrane.structure.cg_particle import CGProtein
from pymembrane.parameters.thylakoid.protein_default import prepare_atomic_protein
from pymembrane.structure.membrane import Membrane
from pymembrane.parameters.thylakoid.plants.forcefields.ff_atomclash import forcefield_atomclash

# Load atomic-level proteins
atomic_lhcii = prepare_atomic_protein('lhcii')
atomic_c2s2m2 = prepare_atomic_protein('c2s2m2')
atomic_c2s2 = prepare_atomic_protein('c2s2')
atomic_cytb6f = prepare_atomic_protein('cytb6f')
atomic_c2 = prepare_atomic_protein('c2')


# Function to create a coarse-grained protein
def prepare_cgpart_by_type(type, loc, R2_orient):
    protein_map = {
        'lhcii': atomic_lhcii,
        'cytb6f': atomic_cytb6f,
        'c2s2m2': atomic_c2s2m2,
        'c2': atomic_c2,
        'c2s2': atomic_c2s2
    }
    if type not in protein_map:
        raise ValueError(f'Invalid protein type: {type}')

    cg_prot = CGProtein(protein_map[type], name=type)
    cg_prot.rotate_by_matrix(R2_orient)
    cg_prot.translate([loc[0], loc[1], 0])
    return cg_prot


# Main function to process membranes and compute RDF
def main():
    membrane_file_list =  []# get your list of files

    rdf_list = []

    for membrane_file in membrane_file_list:
        print(f"Loading: {membrane_file}")
        membrane_dict = np.load(membrane_file, allow_pickle=True)

        # Prepare proteins
        list_cgpart = [prepare_cgpart_by_type(type, loc, R2_orient)
                       for type, loc, R2_orient in zip(membrane_dict['list_protein_type'],
                                                       membrane_dict['list_pos'],
                                                       membrane_dict['list_R2_orient'])]

        boundary = 'square' # define your boundary here

        # Create a membrane object
        membrane = Membrane(list_proteins=list_cgpart,
                            membrane_size=350,
                            boundary=boundary,
                            function_forcefield=forcefield_atomclash)

        # Compute RDF
        rdf_values, bin_centers = membrane.rdf(r=600, delta_r=50, protein_types=['c2s2m2'],
                                               edge_correct=True)
        rdf_list.append(rdf_values)
        # to run nndf you might chose to run paired or convolved
        # if paired_nndf:
        #     nndf_values, nndf_bin_centers, phi = membrane.paired_nndf(r=r_nndf, delta_r=delta_r_nndf,
        #                                                                       source_types=source_types,
        #                                                                       target_types=target_types)
        # else:
        #     nndf_values, nndf_bin_centers, phi = membrane.nndf(r=r_nndf, delta_r=delta_r_nndf,
        #                                                                protein_types=protein_types)
        # this gives you the histogram for nndf and the list of delta phi for poteins and thier next neighbour

    # Compute mean RDF over all simulations
    rdf_min_size = min(len(arr) for arr in rdf_list)
    mean_rdf = np.mean([arr[:rdf_min_size] for arr in rdf_list], axis=0)
    std_rdf = np.std([arr[:rdf_min_size] for arr in rdf_list], axis=0)

    # you plot the mean rdf and if you want you can do the std_rdf as well


# Run the function
if __name__ == "__main__":
    main()