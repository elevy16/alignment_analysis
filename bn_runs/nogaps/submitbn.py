#//=============================================================
#//Copyright(c) 2011 G. Gogoshin
#//Distributed under MIT-style license. 
#//(see LICENSE.txt or visit http://opensource.org/licenses/MIT)
#//=============================================================


# Do not modify next 6 line
import sys
sys.path.append('/Users/estherlevy/repos/bnomics')
import bnomics

# First load the datafile
filename=sys.argv[1]
dat=bnomics.dutils.loader(filename)

# Modifications possible below

##############################
# Now discretize the variables with
#dat.quantize_all(bins=4)

# Other options include 
# dat.bin_discretize(var_list=[1,2,3],bins=3)
# which takes a list of variables and bin number as arguments.
# To discretize 1st, 2nd, and 3rd variables (count is from 0) do
# dat.bin_discretize([1,2,3])
# To discretize a range of variables [i,...,j], you can use the command
# range(i,j+1) like so
# dat.bin_discretize(range(1,11))


#######################
# Initialize the search

srch = bnomics.search( dat, 'cMU' )

#The objective function (metric) can be selected by adding a string parameter to
#the search argument list like so: 
#srch = bnomics.search( dat, "MDL")
# The default is "MU". Implemented scoring functions are
# MU/MDL/BDeu/BDeu20/K2. But if the C extension was compiled by running 'make'
# in the folder with Makefile faster implementations cMU/cMDL/cBDeu/cBDeu20/cK2
# represent a faster alternative.

####################
# Perform the search
srch.restarts( nrestarts=50 )

# There are 2 arguments that can be passed into the gsrestarts function
# nrestarts - number of restarts performed during the search
# tol - lower bound of the numerical tolerance
# Both arguments are used as a stopping criterion for the searchin algorithm.


################################################################################
# Save the reconstructed BN structure in dotfile.dot and generate a rendering of
# the result in rendering.pdf (if Graphviz is properly installed).
srch.dot('graphout')

# Another option is to save only a Markov neighborhood of some variable
# srch.dot(cnode=6)
# for example.


