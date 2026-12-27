# LVS setup for the 6T2M cell: the three MOSFET subcircuits are leaf devices whose source and drain may be
# swapped; width and length must agree within netgen's tolerance, which is relative (0.1 %). The exact sizes are
# compared outside netgen (devices_equal).
set cells1 [cells list -all -circuit1]
set cells2 [cells list -all -circuit2]
foreach dev {sky130_fd_pr__nfet_01v8 sky130_fd_pr__nfet_01v8_lvt sky130_fd_pr__pfet_01v8} {
    foreach {c cells} [list -circuit1 $cells1 -circuit2 $cells2] {
        if {[lsearch $cells $dev] >= 0} {
            permute "$c $dev" 1 3
            property "$c $dev" tolerance {w 0.001} {l 0.001}
            property "$c $dev" parallel disable
        }
    }
}
