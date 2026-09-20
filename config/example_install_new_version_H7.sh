#!/bin/bash


## start with:  svn checkout url foldername
## cd foldername

# VERSION SPECIFIC PARAMETER!
export XBEACH_PROJECT_ID=my_version

export MODULEPATH=$MODULEPATH:/opt/apps/modules

# start with anaconda since it overwrites gcc !!!
module load miniconda/py312_24.7.1-0

module load gcc/12.2.0_gcc12.2.0
module load hdf5/1.14.0_gcc12.2.0
module load netcdf/4.9.2_4.6.1_gcc12.2.0
module load openmpi/4.1.5_gcc12.2.0
export PATH=/opt/apps/curl/8.8.0_gcc12.2.0/bin:$PATH

make distclean

./autogen.sh

mkdir -p "/opt/apps/xbeach/"$XBEACH_PROJECT_ID"_gcc_12.2.0_openmpi_4.1.5_HEAD"

FCFLAGS="-I/opt/apps/curl/8.8.0_gcc12.2.0/bin -L/opt/apps/curl/8.8.0_gcc12.2.0/lib -lcurl -I/opt/apps/netcdf/4.9.2_4.6.1_gcc12.2.0/include -mtune=corei7-avx -funroll-loops --param max-unroll-times=4 -ffree-line-length-none -O3 -ffast-math" ./configure  --with-netcdf --with-mpi --prefix="/opt/apps/xbeach/"$XBEACH_PROJECT_ID"_gcc_12.2.0_openmpi_4.1.5_HEAD"

make
make install

#cd $SVNPATH"/install"

#tar -cf $SVNPATH"/artifacts.tar" bin lib

cd /config/

/usr/share/Modules/bin/createmodule.py -p "/opt/apps/xbeach/"$XBEACH_PROJECT_ID"_gcc_12.2.0_openmpi_4.1.5_HEAD" ./teamcity-env.sh > "/opt/apps/modules/xbeach/xbeach-"$XBEACH_PROJECT_ID"_gcc_12.2.0_openmpi_4.1.5_HEAD"

chmod 777 "/opt/apps/modules/xbeach/xbeach-"$XBEACH_PROJECT_ID"_gcc_12.2.0_openmpi_4.1.5_HEAD"