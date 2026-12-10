drc off
snap internal
scalegrid 1 2
load e060
select top cell
extract style ngspice(orig)
extract all
ext2spice default
ext2spice format ngspice
ext2spice cthresh 0
ext2spice -o e060_pex.spice
quit -noprompt
