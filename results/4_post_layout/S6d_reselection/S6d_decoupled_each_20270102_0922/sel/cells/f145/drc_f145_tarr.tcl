drc off
snap internal
scalegrid 1 2
load f145_tarr
select top cell
expand
flatten f145_tarr_flat
load f145_tarr_flat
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
