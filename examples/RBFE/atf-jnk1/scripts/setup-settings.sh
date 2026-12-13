#basename of the receptor pdb file
receptor=jnk1

#multiple mutations (arbitrary number k >= 1 of anchor points and sidechains)
#format (2 + 4*k fields):
# lig1 lig2  anchors_lig1_1 ... anchors_lig1_k  sidechain_lig1_1 ... sidechain_lig1_k  anchors_lig2_1 ... anchors_lig2_k  sidechain_lig2_1 ... sidechain_lig2_k
# (use "none" or "[]" for an empty sidechain atom list)
multiple_mutations=(
    "18635-1  18658-1  2,1,3  5,4,6  20,19,31    40,41,42,43   36,37,38,39  21,33,34,35    2,1,3  5,4,6  24,23,41    19,20,36,37,38  17,18,33,34,35  25,43,44,45,47"
)
