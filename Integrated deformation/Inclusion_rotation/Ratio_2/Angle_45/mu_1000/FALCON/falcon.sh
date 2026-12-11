##############################################################################################################################
################ Script to run the code. Modify only the names of the variables enclosed in curly brackets!!! ################
##############################################################################################################################

name_code=${MAIN:-FALCON_18_incluso}						        # Name of the code
name_parameters=${PARAMETERS:-parametri_stone}					# Name of the parameters file
name_properties=${PROPERTIES:-proprieta_stone}					# Name of the properties file
name_exec=${EXEC:-test}						        	# Name of the executable file
name_file_info=${OUT:-output.code}					        	# Name of the output file with information of the run
name_file_machine=${MACHINE_FILE:-_makefile.machine.Ithil}		# Name of file including directory dependency
mpi_proc=${NMPI:-4}								                # Number of processors for MPI
omp_proc=${NOMP:-1}								                # Number of processors for Open MP
options=${FLAGS:--c -O3 -mtune=native -g}				    	# Options for the compilation

##############################################################################################################################
# Additional options for the compilation

# -Wall -Wextra -Wimplicit-interface -fPIC -fmax-errors=1 -fcheck=all -fbacktrace -fbounds-check -ffpe-trap= -Wrealloc-lhs
# -ffree-line-length-none

##############################################################################################################################
################################################# DO NOT MODIFY THIS PART!!! #################################################
##############################################################################################################################

chmod +x ./_internal_exec
./_internal_exec \
    "$name_code" \
    "$name_parameters" \
    "$name_properties" \
    "$name_exec" \
    "$name_file_info" \
    "$name_file_machine" \
    "$mpi_proc" \
    "$omp_proc" \
    "$options"

##############################################################################################################################
##############################################################################################################################
