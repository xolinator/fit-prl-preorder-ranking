#!/bin/bash

num_of_params=1

if [ $# -ne $num_of_params ]
then
echo This script only accepts one parameter - input string representing tree..
fi

input_string=$1
num_of_processors=$[($(echo $input_string | wc -m) * 2) - 4]
if [ $num_of_processors -eq 0 ]
then
    num_of_processors=1
fi

#preklad c zdrojaku
mpic++ --prefix /usr/local/share/OpenMPI -o pro pro.cpp

#spusteni
mpirun --prefix /usr/local/share/OpenMPI -oversubscribe -np $num_of_processors pro $input_string 2>/dev/null

#uklid
rm -f pro
