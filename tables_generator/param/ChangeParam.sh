#!/bin/bash
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.

# Change param in TmatParam files

refband="C"
newband="L" #"S"
config="David2025AMT" # David2026PhD, vertical...
 
param1="band"
val1="C"
newval1="L" #"S"
param2="LAM"
val2="53.2"
newval2="190.4" #"106.2" "190.4"
for ficparam in `ls TmatParam_${refband}??_${config}`
do 
    echo $ficparam
    type=`echo -e $ficparam | tail -c11`
    newficparam=TmatParam_$newband$type
    cp $ficparam $newficparam
    echo "newficparam= "$newficparam
    echo "replace "$param1":"$val1 " by " $param1":"$newval1
    sed -i -e "s/$param1":"$val1/$param1":"$newval1/g" $newficparam
    sed -i -e "s/$param2":"$val2/$param2":"$newval2/g" $newficparam    
done
