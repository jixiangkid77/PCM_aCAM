drc off
snap internal
scalegrid 1 2
load f014
select top cell
extract style ngspice(orig)
extract all
ext2spice default
ext2spice format ngspice
ext2spice cthresh 0
ext2spice -o f014_pex.spice
quit -noprompt
