#!/bin/bash
# Internal adapter. Run via the WGA stage runner in a fresh, audited task directory.
# Only MafFilter makes keep/discard decisions. Group by actual row count because
# Bio++ rejects absolute thresholds when a requested species is absent.
set -euo pipefail
export LC_ALL=C
bin=$1 input=$2 width=$3 step=$4 gaps=$5 events=$6
[[ "$bin" == /* && -x "$bin" && -f "$input" ]]
for n in "$width" "$step" "$gaps" "$events"; do [[ $n =~ ^[0-9]+$ ]]; done
(( width > 0 && step > 0 && step <= width ))
mkdir transport
read_maf() {
    if [[ $input == *.gz ]]; then gzip -dc -- "$input"; else cat -- "$input"; fi
}
# A column ruler is deliberately excluded from species=(...). It gives exact
# offsets even inside reference gaps. Never insert absent taxa into the analysis.
read_maf | awk -v w="$width" '
function emit(   i,f,track) {
    if (!n) return
    id++
    if (len < w) {
        print id,0,len,"short" > "transport/short"
        return
    }
    f="transport/" n ".maf"
    if (!seen[n]++) print "##maf version=1\n" > f
    print "a score=0" >> f
    for (i=1;i<=n;i++) print "s R" i ".b" id,rows[i] >> f
    track=last
    gsub(/[^A]/,"A",track)
    print "s Ruler.b" id,0,len,"+",len,track "\n" >> f
    close(f)
}
$1=="a" {emit(); n=0}
$1=="s" {rows[++n]=$3 " " $4 " " $5 " " $6 " " $7; last=$7; len=length(last)}
END {emit()}'
: > transport/ranges
if [[ -f transport/short ]]; then cat transport/short >> transport/ranges; fi
for shard in transport/*.maf; do
    [[ -f $shard ]] || continue
    count=$(basename "$shard" .maf)
    species=$(awk -v n="$count" 'BEGIN{for(i=1;i<=n;i++)printf "%sR%d",(i>1?",":""),i}')
    cat > "rows-$count.bpp" <<EOF
input.file=$shard
input.file.compression=none
input.format=Maf
input.dots=error
input.check_sequence_size=yes
output.log=rows-$count.log
maf.filter=AlnFilter2(verbose=no,species=($species),window.size=$width,window.step=$step,max.gap=$gaps,max.pos=$events,relative=no,missing_as_gap=no,file=transport/drop,compression=none),Output(verbose=no,file=transport/keep,compression=none,mask=yes)
EOF
    log=rows-$count.stdout
    "$bin" "param=rows-$count.bpp" > "$log" 2>&1
    # 1.3.1 silently defaults unknown option names. Verify effective values.
    grep -Fq 'MAF Filter, version 1.3.1 ' "$log"
    grep -Eq "Window size[.]+: $width$" "$log"
    grep -Eq "Window step[.]+: $step$" "$log"
    grep -Eq "Max[.] gaps allowed per position[.]+: $gaps$" "$log"
    grep -Eq "Max[.] gap positions allowed[.]+: $events$" "$log"
    grep -Eq 'Missing sequence replaced by gaps[.]+: no$' "$log"
    grep -Fq "MafFilter's done" "$log"
    # Bio++ 2.4.1 logs a fully rejected block without writing it to the
    # trash iterator. Match its explicit verdict in shard order. Never
    # infer a rejection from a missing record or an incomplete log.
    awk -v logpath="rows-$count.log" -v rows="$count" '
    function verdict(    line) {
        while ((getline line < logpath)>0)
            if (line ~ /^ALN CLEANER: block /) return line
        return ""
    }
    $1=="s" && $2~/^Ruler[.]b[0-9]+$/ {
        line=verdict()
        if (index(line, "ALN CLEANER: block " (rows+1) "x" $4 " ")!=1) exit 2
        if (line ~ / was entirely removed[.]/) print substr($2,8),0,$4,"drop"
        else if (line !~ / is clean and kept as is[.]| will be split into /) exit 2
    }
    END {if (verdict()!="") exit 2}' "$shard" >> transport/ranges
    for kind in keep drop; do
        awk -v k="$kind" '
        $1=="a" {blocks++}
        $1=="s" && $2~/^Ruler\.b[0-9]+$/ {
            if ($5!="+" || $4!=length($7) || $7~/[^A]/) exit 2
            print substr($2,8),$3,$4,k
            rulers++
        }
        END {if (blocks!=rulers) exit 2}' "transport/$kind" >> transport/ranges
    done
    unlink "$shard"
    unlink transport/keep
    unlink transport/drop
done
sort -T transport -k1,1n -k2,2n transport/ranges > transport/ordered
# Copy native intervals from the original text to preserve IUPAC, mask case,
# strand, names and attributes even when a library normalizes symbols.
awk 'BEGIN {print "##maf version=1\n"}' > retained.maf
cp retained.maf discarded.maf
read_maf | awk '
function fail(msg) {failed=1; print msg, id > "/dev/stderr"; exit 2}
function advance(   line) {
    have=(getline line < "transport/ordered")
    if(have<0) fail("cannot read native fragment map")
    if(have) split(line,a," ")
}
function emit(   pos,f,i,seg,size,reason) {
    if (!n) return
    id++; pos=0
    while (have && a[1]==id) {
        if (a[2]!=pos || a[3]<=0 || pos+a[3]>len) fail("invalid partition")
        reason=a[4]
        f=(reason=="drop" ? "discarded.maf" : "retained.maf")
        print header >> f
        for (i=1;i<=n;i++) {
            seg=substr(seq[i],pos+1,a[3])
            size=length(seg)-gsub(/-/,"-",seg)
            printf "s %s %.0f %d %s %s %s\n",src[i],start[i],size,strand[i],total[i],seg >> f
            start[i]+=size
        }
        print "" >> f
        print id,pos,pos+a[3],reason,++ordinal[f] > "fragments.tsv"
        totals[reason]+=a[3]
        counts[reason]++
        pos+=a[3]
        advance()
    }
    if(pos!=len) fail("incomplete native partition")
}
BEGIN {OFS="\t"; print "block","start0","end0","decision","output_block" > "fragments.tsv"; advance()}
$1=="a" {emit(); n=0; header=$0}
$1=="s" {n++; src[n]=$2; start[n]=$3; strand[n]=$5; total[n]=$6; seq[n]=$7; len=length($7)}
END {if(!failed){
    emit()
    if(have) fail("unmatched native interval")
    print "decision","fragments","columns" > "decisions.tsv"
    split("keep drop short",keys," ")
    for (j=1;j<=3;j++) print keys[j],counts[keys[j]]+0,totals[keys[j]]+0 > "decisions.tsv"
}}'
gzip -n retained.maf discarded.maf fragments.tsv
unlink transport/ranges
unlink transport/ordered
if [[ -f transport/short ]]; then unlink transport/short; fi
rmdir transport
