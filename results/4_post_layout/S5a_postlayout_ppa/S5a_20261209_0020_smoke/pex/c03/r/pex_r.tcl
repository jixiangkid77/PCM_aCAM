drc off
snap internal
scalegrid 1 2
load c03
select top cell
extract style ngspice(orig)
extract do resistance
extract all
ext2sim labels on
ext2sim
extresist tolerance 0
extresist all
ext2spice default
ext2spice format ngspice
ext2spice cthresh 0
ext2spice extresist on
ext2spice -o c03_r.spice
quit -noprompt
