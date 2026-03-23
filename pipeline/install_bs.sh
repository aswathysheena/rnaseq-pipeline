#!/usr/bin/env bash
set -euo pipefail

# Install location inside conda env
PREFIX=$CONDA_PREFIX/bin

##Download bs exec for latest BaseSpace CLI
mkdir -p $HOME/bin
wget "https://launch.basespace.illumina.com/CLI/latest/amd64-linux/bs" -O $HOME/bin/bs

##Give Permissions to  the path
chmod u+x $HOME/bin/bs

#Copy to conda env path
cp $HOME/bin/bs $CONDA_PREFIX/bin/  

#Make sure have peremissions
chmod +x $CONDA_PREFIX/bin/bs


##NOTE: Please make sure you have placed your BaseSpace API key in ~/.basespace_key file. This cannot be automated due to security reasons.