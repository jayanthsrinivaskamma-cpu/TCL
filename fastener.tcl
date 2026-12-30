# Ring of RBE2 fasteners between two cylindrical shell components (units: mm)
set pitch 10.0              ;# target pitch around the circumference
set tol   0.5               ;# how far a node may be off the ring

proc nxyz {n} { return [hm_getvalue nodes id=$n dataname=coordinates] }
proc sub {a b} { set r {}; foreach x $a y $b { lappend r [expr {$x-$y}] }; return $r }
proc dot {a b} { set s 0.0; foreach x $a y $b { set s [expr {$s+$x*$y}] }; return $s }
proc dist {a b} { set d [sub $a $b]; return [expr {sqrt([dot $d $d])}] }
proc cross {a b} {
    lassign $a ax ay az
    lassign $b bx by bz
    return [list [expr {$ay*$bz-$az*$by}] [expr {$az*$bx-$ax*$bz}] [expr {$ax*$by-$ay*$bx}]]
}

proc compnodes {prompt} {
    *createmarkpanel comps 1 $prompt
    set c [lindex [hm_getmark comps 1] 0]
    if {$c eq ""} { error "No component selected" }
    *createmark nodes 2 "by comp id" $c
    set out {}
    foreach n [hm_getmark nodes 2] { lappend out [list $n [nxyz $n]] }
    return $out
}

proc nearest {pt nodes} {
    set best 1e30
    foreach item $nodes {
        lassign $item n xyz
        set d [dist $pt $xyz]
        if {$d < $best} { set best $d; set id $n }
    }
    return $id
}

set top [compnodes "Select TOP plate component"]
set bot [compnodes "Select BOTTOM plate component"]

*createlistpanel nodes 1 "Pick 3 nodes on the SAME ring of the top plate, well apart; first = start"
lassign [hm_getlist nodes 1] n1 n2 n3
if {$n3 eq ""} { error "Pick three nodes" }

# circle through the three nodes
set A [nxyz $n1]
set a [sub [nxyz $n2] $A]
set b [sub [nxyz $n3] $A]
set n [cross $a $b]
set nn [dot $n $n]
if {$nn < 1e-6} { error "The three nodes are in line" }
set m {}
foreach x $a y $b { lappend m [expr {[dot $a $a]*$y - [dot $b $b]*$x}] }
set C {}
foreach p $A q [cross $m $n] { lappend C [expr {$p + $q/(2.0*$nn)}] }
set r [dist $C $A]

# local directions: u = axis, v = towards start node, w = around the ring
set u {}
foreach x $n { lappend u [expr {$x/sqrt($nn)}] }
set v {}
foreach x [sub $A $C] { lappend v [expr {$x/$r}] }
set w [cross $u $v]

# top nodes lying on this ring
set ring {}
foreach item $top {
    set d [sub [lindex $item 1] $C]
    set h [dot $d $u]
    set rad [expr {sqrt(abs([dot $d $d] - $h*$h))}]
    if {abs($h) <= $tol && abs($rad - $r) <= $tol} { lappend ring $item }
}

set twopi [expr {2.0*acos(-1.0)}]
set nr [expr {int(round($twopi*$r/$pitch))}]
puts "Ring nodes = [llength $ring], wanted = $nr, radius = [format %.2f $r]"
if {[llength $ring] < 8} { error "Ring not found: check your three picks" }

# find and check every pair before creating anything
set pairs {}
set usedT [dict create]
set usedB [dict create]
for {set i 0} {$i < $nr} {incr i} {
    set t [expr {$twopi*$i/$nr}]
    set P {}
    foreach c $C p $v q $w { lappend P [expr {$c + $r*(cos($t)*$p + sin($t)*$q)}] }
    set nt [nearest $P $ring]
    if {[dict exists $usedT $nt]} { error "Top node $nt picked twice: ring is coarse or incomplete" }
    set nb [nearest [nxyz $nt] $bot]
    if {$nt == $nb} { error "Node $nt is in both selections: check components" }
    if {[dict exists $usedB $nb]} {
        set gap [format %.2f [dist [nxyz $nt] [nxyz $nb]]]
        error "Bottom node $nb is nearest to top nodes [dict get $usedB $nb] and $nt (gap $gap)"
    }
    dict set usedT $nt 1
    dict set usedB $nb $nt
    lappend pairs [list $nt $nb]
}

if {![hm_entityinfo exist comps "RBE2_fasteners" -byname]} {
    *createentity comps includeid=0 name="RBE2_fasteners"
}
*currentcollector components "RBE2_fasteners"

foreach pair $pairs {
    lassign $pair nt nb
    *createmark nodes 2 $nb
    *rigidlink $nt 2 123456
}
puts "[llength $pairs] RBE2s created, pitch about [format %.2f [expr {$twopi*$r/$nr}]]"