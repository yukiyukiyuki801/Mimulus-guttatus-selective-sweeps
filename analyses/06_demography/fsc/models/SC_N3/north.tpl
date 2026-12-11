// FSC27; sample 0 ancestral, sample 1 derived; N are haploid gene copies
2 samples to simulate :
//Deme sizes
NA0
ND0
//Sample sizes
20
20
//Growth rates
0
0
//Migration matrices
3
//Matrix 0
0 MA_YOUNG
MD_YOUNG 0
//Matrix 1
0 MA_OLD
MD_OLD 0
//Matrix 2
0 0
0 0
//Events (FSC sorts by time); keep preserves the current migration matrix
7 historical events
TA1 0 0 0 NA1 0 keep absoluteResize
TA2 0 0 0 NA2 0 keep absoluteResize
TD1 1 1 0 ND1 0 keep absoluteResize
TD2 1 1 0 ND2 0 keep absoluteResize
TMCHANGE 0 0 0 1 0 1
TFLOW 0 0 0 1 0 2
TSPLIT 1 0 1 NROOT 0 2 absoluteResize
//Independent loci
1 0
//Linkage blocks
1
//Data
FREQ 1 0 1.5e-8 OUTEXP
