drc off
snap internal
scalegrid 1 2
load c00
select top cell
extract style ngspice(orig)
extract all
ext2spice default
ext2spice format ngspice
ext2spice cthresh 0
ext2spice -o c00_pex.spice
quit -noprompt
