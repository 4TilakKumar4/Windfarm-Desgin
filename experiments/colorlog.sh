#!/bin/bash
# Follow a Gurobi log in the terminal, with each kind of line in its own colour:
#
#   red, bold      limits reached, errors, warnings, "Memory limit", "Time limit"
#   green, bold    new incumbent (node lines starting with H or *), final result lines
#   yellow         root relaxation result and other lines about the lower bound
#   cyan           barrier iterations (iteration, LP upper value, LP lower value, ...)
#   blue           branch-and-bound node lines (incumbent, bound, gap, time)
#   magenta        phase headers: presolve, barrier statistics, root, cutting planes
#   grey           everything else (parameters, model size)
#
# Usage (from the repository root):
#   experiments/colorlog.sh                     # overnight run: last 40 lines, then live
#   experiments/colorlog.sh --start             # overnight run: from the first line, then live
#   experiments/colorlog.sh <log>               # another log: last 40 lines, then live
#   experiments/colorlog.sh <log> --start       # another log: from the first line, then live
#   experiments/colorlog.sh <log> --all         # whole file once, not live

LOG="results/regionB_vns_overnight_gurobi.log"
MODE=""
for arg in "$@"; do
    case "$arg" in
        --start|--all) MODE="$arg" ;;
        *) LOG="$arg" ;;
    esac
done

colour() {
    awk '
    BEGIN { R="\033[1;31m"; G="\033[1;32m"; Y="\033[33m"; C="\033[36m";
            B="\033[34m"; M="\033[35m"; D="\033[90m"; N="\033[0m" }
    /[Ll]imit reached|[Ee]rror|[Ww]arning|[Ii]nfeasible/          { print R $0 N; next }
    /^[H*] *[0-9]+ +[0-9]+ / || /^(Best objective|Solution count|Optimal solution)/ \
                                                                   { print G $0 N; next }
    /Root relaxation|best bound|Cutting planes|BestBd/             { print Y $0 N; next }
    /^ *[0-9]+ +[-+]?[0-9]\.[0-9]+e[-+][0-9]+ +[-+]?[0-9]\.[0-9]+e[-+][0-9]+/ \
                                                                   { print C $0 N; next }
    /^ +[0-9]+ +[0-9]+ .*%.*s$/                                    { print B $0 N; next }
    /Presolve|Barrier|barrier|Ordering|Factor|Root|Explored|Nodes/ { print M $0 N; next }
                                                                   { print D $0 N }
    '
}

if [ "$MODE" = "--all" ]; then
    colour < "$LOG"
elif [ "$MODE" = "--start" ]; then
    tail -n +1 -F "$LOG" | colour
else
    tail -n 40 -F "$LOG" | colour
fi
