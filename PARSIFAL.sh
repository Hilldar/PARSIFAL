#!/bin/bash
#
# Authors:
# Riccardo Farinelli 	<rfarinelli@fe.infn.it>
# Lia Lavezzi        	<lia.lavezzi@to.infn.it>
# Francesco Chiapponi	<chiappon@bo.infn.it>
#
# All rights reserved
# For the licensing terms see $PARSIFAL/LICENSE
#

#################
# PARSIFAL:INIT #
#################

QUI=$PWD

if [ $# -eq 0 ]
then
    echo "Missing options!"
    echo "(run $0 -h for help)"
    echo ""
    exit 0
fi

##################
# PARSIFAL:BEGIN #
##################
PARSIFAL="${PARSIFAL:-$QUI}"
start=$(date +%s.%N)
cd "$PARSIFAL"
#################
# PARSIFAL:NAME #
#################
echo
echo " ###############"
echo " ## PARSIFAL ##"
echo " ###############"
echo

while getopts "MmethgTsvuSAO" OPTION; do
    case $OPTION in
	e)
	    echo "Hello world"
	    ;;
	h)
		echo "Default directory:"
	    echo "   "$PARSIFAL
	    echo " "
        echo "Usage:"
        echo ""
	    echo "   -m     ->   make PARSIFAL"
	    echo "   -M     ->   make clean all"
	    echo "   -t     ->   run deterministic 3-ASIC regression test (2 threads)"
	    echo "   -T     ->   run full test suite (run_list validate + OpenMP 1T/2T regression + 3-ASIC smoke)"
	    echo "   -s     ->   run 1-event 3-ASIC smoke test (runs 0, 1, 2 at 0 deg)"
	    echo "   -v     ->   validate run_list.txt schema and duplicate IDs"
	    echo "   -u     ->   update deterministic regression baseline (tests/baseline.json)"
	    echo "   -g     ->   open run_list.txt GUI generator"
            echo "   -e     ->   to execute echo \"hello world\""
	    echo "   -S i   ->   run scan angle in i config"
	    echo "   -S i j ->   run i config and j angle (deg)"  
	    echo "   -A i   ->   analyze i config"
	    echo "   -O i j .>   open root file i config and j angle"
            ;;

	m)
	    make
	    ;;
	M)
	    make clean all
	    ;;
	t)
	    bash tests/regression_test.sh
	    ;;
	T)
	    echo "=== [1/3] Validating run_list.txt ==="
	    python3 .agents/skills/parsifal-run-list/scripts/run_list_tool.py validate --quiet || exit $?
	    echo "=== [2/3] OpenMP thread-invariance regression test (1T & 2T) ==="
	    bash tests/regression_test.sh --threads 1 || exit $?
	    bash tests/regression_test.sh --threads 2 || exit $?
	    echo "=== [3/3] 1-event 3-ASIC smoke test (runs 0, 1, 2 at 0 deg) ==="
	    for r in 0 1 2; do
		./bin/Simulate "$r" 0 || exit $?
		./bin/Analysis "$r" 0 || exit $?
	    done
	    echo "=== ALL PARSIFAL TESTS PASSED ==="
	    ;;
	s)
	    for r in 0 1 2; do
		./bin/Simulate "$r" 0 || exit $?
		./bin/Analysis "$r" 0 || exit $?
	    done
	    ;;
	v)
	    python3 .agents/skills/parsifal-run-list/scripts/run_list_tool.py validate --quiet
	    ;;
	u)
	    bash tests/regression_test.sh --update-baseline
	    ;;
	g)
	    python3 tools/run_list_gui.py
	    ;;
	S)
	    mkdir -p pdf/backup
	    # Archive only per-event channel debug plots without touching scan PDFs or presentations
	    find pdf -maxdepth 1 -type f \( -name 'Event_*_Channel_*.pdf' -o -name 'Event_*_Channel_*.png' \) -exec mv -t pdf/backup {} +
	    if [ -z "$3" ]
	    then 
		./bin/Simulate $2 0
		./bin/Analysis $2 0
	    else
		if [ $2 -ge 0 ]
		then
                    ./bin/Simulate $2 $3
		    ./bin/Analysis $2 $3
		fi
	    fi
	    ;;
	A)
	    if [ -z "$3" ]
            then
                ./bin/Analysis $2
            else
                if [ $2 -ge 0 ]
                then
                    ./bin/Analysis $2 $3
                fi
            fi
	    echo
	    head -n 1 run_list.txt
	    awk -v r="$2" '$1 == r { print; exit }' run_list.txt
	    echo
            echo -e "Angle \t Qind MPV \t Qread \t \t RatioQ \t Size \t \t CCres \t \t TPCres \t T0res \t \t Eff \t \t Eff_TPC \t CCrms"
            cat data/$2/summary.txt
            echo
            ;;
	O)
	    root -l data/$2/run_angle$3.root
    esac
done

######################
# PARSIFAL:TERMINATE #
######################
cd $QUI
end=$(date +%s.%N)
echo ""
echo "Duration of the used command: $(awk -v s="$start" -v e="$end" 'BEGIN {print e - s}') seconds"
echo
