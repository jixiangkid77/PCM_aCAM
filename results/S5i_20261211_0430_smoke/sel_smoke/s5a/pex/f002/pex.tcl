drc off
snap internal
scalegrid 1 2
load f002
select top cell
extract style ngspice(orig)
extract all
ext2spice default
ext2spice format ngspice
ext2spice cthresh 0
ext2spice -o f002_pex.spice
quit -noprompt
