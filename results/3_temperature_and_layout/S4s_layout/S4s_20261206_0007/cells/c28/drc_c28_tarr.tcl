drc off
snap internal
scalegrid 1 2
load c28_tarr
select top cell
expand
flatten c28_tarr_flat
load c28_tarr_flat
drc style drc(full)
drc on
drc check
drc catchup
select top cell
set e [drc listall why]
set n 0
foreach {msg boxes} $e { incr n [llength $boxes]; puts "DRCERR [llength $boxes] :: $msg :: [lindex $boxes 0]" }
puts "DRCTOTAL $n"
quit -noprompt
