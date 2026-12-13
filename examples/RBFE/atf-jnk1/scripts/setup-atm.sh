#!/bin/bash

#load settings
work_dir=$(pwd)
scripts_dir=${work_dir}/scripts
. ${scripts_dir}/setup-settings.sh || exit 1

cd ${work_dir} || exit 1

#
# multiple transformations (arbitrary number of anchor points and sidechains)
#
for spec_entry in "${multiple_mutations[@]}" ; do

    #return to main work directory for each ligand pair
    cd ${work_dir} || exit 1

    #mutation specifications:
    # lig1 lig2 anchors_lig1_1..k sidechain_lig1_1..k anchors_lig2_1..k sidechain_lig2_1..k
    read -ra specs <<< "${spec_entry}" || exit 1
    if [ ${#specs[@]} -eq 0 ] ; then
        continue
    fi
    if [ ${#specs[@]} -lt 6 ] || [ $(( (${#specs[@]} - 2) % 4 )) -ne 0 ] ; then
        echo "Error: invalid multiple_mutations specification '${spec_entry}'." >&2
        echo "Expected 2 + 4*k fields: lig1 lig2 <k lig1 anchors> <k lig1 sidechains> <k lig2 anchors> <k lig2 sidechains> (got ${#specs[@]})." >&2
        exit 1
    fi

    lig1=${specs[0]} || exit 1
    lig2=${specs[1]} || exit 1
    nsites=$(( (${#specs[@]} - 2) / 4 ))

    lig1_anchors_arr=("${specs[@]:2:nsites}")
    lig1_sides_arr=("${specs[@]:2+nsites:nsites}")
    lig2_anchors_arr=("${specs[@]:2+2*nsites:nsites}")
    lig2_sides_arr=("${specs[@]:2+3*nsites:nsites}")

    lig1_anchors="${lig1_anchors_arr[*]}"
    lig1_sides="${lig1_sides_arr[*]}"
    lig2_anchors="${lig2_anchors_arr[*]}"
    lig2_sides="${lig2_sides_arr[*]}"

    #build Tcl brace-grouped lists for vmd_template.in
    vmd_lig1_anchors=""
    vmd_lig2_anchors=""
    vmd_lig1_sides=""
    vmd_lig2_sides=""
    for (( m=0; m<nsites; m++ )) ; do
        a1="${lig1_anchors_arr[$m]//,/ }"
        a2="${lig2_anchors_arr[$m]//,/ }"
        s1_raw="${lig1_sides_arr[$m]}"
        s2_raw="${lig2_sides_arr[$m]}"
        if [[ "${s1_raw,,}" == "none" || "${s1_raw}" == "-" || "${s1_raw}" == "[]" ]] ; then
            s1=""
        else
            s1="${s1_raw//,/ }"
        fi
        if [[ "${s2_raw,,}" == "none" || "${s2_raw}" == "-" || "${s2_raw}" == "[]" ]] ; then
            s2=""
        else
            s2="${s2_raw//,/ }"
        fi
        vmd_lig1_anchors+="{${a1}} "
        vmd_lig2_anchors+="{${a2}} "
        vmd_lig1_sides+="{${s1}} "
        vmd_lig2_sides+="{${s2}} "
    done
    vmd_lig1_anchors="${vmd_lig1_anchors% }"
    vmd_lig2_anchors="${vmd_lig2_anchors% }"
    vmd_lig1_sides="${vmd_lig1_sides% }"
    vmd_lig2_sides="${vmd_lig2_sides% }"

    #creates system in complexes folder
    jobname=${receptor}-${lig1}-${lig2}
    jobwdir=${work_dir}/complexes/${jobname}

    echo "Processing ligand pair ($nsites sites) $lig1 $lig2 ..."

    mkdir -p ${jobwdir} || exit 1
    cd ${jobwdir} || exit 1

    #slurm/bash batch script
    sed "s#<JOBNAME>#${jobname}#g ; s#<WORKDIR>#${jobwdir}# ; s#<SCRIPTS_DIR>#${scripts_dir}# ; s#<CONDADIR>#${CONDA_PREFIX}# ; s#<CONDAENV>#${CONDA_DEFAULT_ENV}# ; s#<RCPT>#${receptor}# ; s#<LIG1>#${lig1}# ; s#<LIG2>#${lig2}# ; s#<LIG1_ANCHORS>#${lig1_anchors}# ; s#<LIG1_SIDECHAINS>#${lig1_sides}# ; s#<LIG2_ANCHORS>#${lig2_anchors}# ; s#<LIG2_SIDECHAINS>#${lig2_sides}#" < ${scripts_dir}/run_template.sh > ${jobwdir}/run.sh

    #vmd script template
    sed "s#<LIG1_ANCHOR_ATOMS_LIST>#${vmd_lig1_anchors}# ; s#<LIG2_ANCHOR_ATOMS_LIST>#${vmd_lig2_anchors}# ; s#<LIG1_SIDECHAIN_ATOMS_LIST>#${vmd_lig1_sides}# ; s#<LIG2_SIDECHAIN_ATOMS_LIST>#${vmd_lig2_sides}#" < ${scripts_dir}/vmd_template.in > ${jobwdir}/vmd_template.in

done
