// #!/usr/bin/env nextflow
nextflow.enable.dsl = 2

import java.security.MessageDigest

/*
------------------------------------------------------------
Parameters + defaults
------------------------------------------------------------
*/
params.outdir      = params.outdir      ?: "results"
params.gatk_docker = params.gatk_docker ?: "broadinstitute/gatk:4.5.0.0"
params.max_sm_len  = params.max_sm_len  ?: 200
// Optional: path to an already-merged (pre-header-fix) BAM. When set, the slow merge is skipped
// and only the SM rewrite + reheader + index run on it. --bams is still used to build the SM name.
params.premerged_bam = params.premerged_bam ?: null

// --- BAM streaming test (diagnostic; does not merge anything) ---
// When stream_test is true, the pipeline skips merging and instead checks whether a BAM can be
// read straight from S3 by region (no staging of the whole file). Launch it on the dataset that
// holds the big BAM: the first entry of --bams (filled in by .cirro/preprocess.py) is used, or
// pass --stream_bam s3://bucket/path/merged.bam explicitly. The .bai must sit next to it.
if (!params.containsKey('stream_test'))       params.stream_test       = false
if (!params.containsKey('stream_bam'))        params.stream_bam        = null
if (!params.containsKey('stream_region_bp'))  params.stream_region_bp  = 200000
if (!params.containsKey('stream_aws_region')) params.stream_aws_region = "us-east-1"
if (!params.containsKey('stream_container'))  params.stream_container  = "quay.io/biocontainers/samtools:1.20--h50ea8bc_0"


/*
------------------------------------------------------------
Input BAM handling
------------------------------------------------------------
*/
def bamList = params.bams

if( !bamList || (bamList instanceof List && bamList.isEmpty()) )
    error "Missing required --bams"

/* allow comma-separated CLI input */
if( !(bamList instanceof List) )
    bamList = bamList.toString().split(/\s*,\s*/).findAll{ it }


/*
------------------------------------------------------------
Helper: MD5 hash generator
------------------------------------------------------------
*/
String md5(String s) {
    MessageDigest
        .getInstance("MD5")
        .digest(s.getBytes("UTF-8"))
        .encodeHex()
        .toString()
}


/*
------------------------------------------------------------
Create ONE unified sample name (SM)
------------------------------------------------------------
Mutect2 wants one sample identity in the merged BAM header.
We derive it from all BAM names.
------------------------------------------------------------
*/
def smParts = bamList.collect { p ->
    def n = new File(p.toString()).getName()
    n = n.replaceAll(/\.bam(\.bai)?$/, '')
    n = n.replaceAll(/\.sorted$/, '')
    n
}

def smJoined = smParts.join('__')

def unifiedSM =
    (smJoined.size() <= (params.max_sm_len as int))
        ? smJoined
        : "MERGED_${smParts.size()}_${md5(smJoined).substring(0,12)}"

println "Will merge ${bamList.size()} BAM(s)"
println "Unified SM = ${unifiedSM}"


/*
============================================================
PROCESSES — MERGE_BAMS then FIX_SM_HEADER
============================================================
What this does:
- Merge BAMs with MergeSamFiles
- Keep existing read groups / RGIDs
- Rewrite ONLY the SM tag in each @RG header line
- Reheader merged BAM
- Reindex final BAM
============================================================
*/
process MERGE_BAMS {

    // Slow step (hours). Kept separate from the header fix so a header problem
    // never forces a repeat of the merge.
    tag "merge_all"
    container "${params.gatk_docker}"

    input:
        path bams

    output:
        path "merged.preheader.bam"

    script:
        def inputFlags = bams.collect { "-I ${it}" }.join(' ')

    """
    set -euo pipefail
    echo "=== MERGING BAMs ==="
    gatk MergeSamFiles \\
        ${inputFlags} \\
        -O merged.preheader.bam
    """
}


process FIX_SM_HEADER {

    // Fast step: SM rewrite + reheader + index.
    tag "reheader"
    container "${params.gatk_docker}"
    publishDir "${params.outdir}", mode: 'copy'

    input:
        path preheader_bam
        val unified_sm
        val manifest_lines

    output:
        path "merged.bam"
        path "merged.bam.bai"
        path "merged.sm_manifest.txt"

    script:
        def manifestText = manifest_lines.join('\n')

    """
    set -euo pipefail

    # provenance
    cat > merged.sm_manifest.txt << EOF
unified_SM=${unified_sm}
inputs:
${manifestText}
EOF

    echo "=== EXTRACT ORIGINAL HEADER ==="
    samtools view -H ${preheader_bam} > merged.header.sam

    echo "=== REWRITE ONLY SM ON @RG LINES ==="
    awk -v SM="${unified_sm}" 'BEGIN{FS=OFS="\\t"}
        /^@RG/ {
            found=0
            for (i=1; i<=NF; i++) {
                if (\$i ~ /^SM:/) {
                    \$i = "SM:" SM
                    found=1
                }
            }
            if (!found) {
                \$0 = \$0 OFS "SM:" SM
            }
            print
            next
        }
        { print }
    ' merged.header.sam > merged.header.smfixed.sam

    echo "=== VALIDATE HEADER SM VALUES ==="
    grep '^@RG' merged.header.smfixed.sam > rg_lines.txt || true

    if [[ ! -s rg_lines.txt ]]; then
        echo "ERROR: merged BAM header has no @RG lines; cannot define SM for Mutect2." >&2
        exit 1
    fi

    awk 'BEGIN{FS="\\t"}
        /^@RG/ {
            for (i=1; i<=NF; i++) {
                if (\$i ~ /^SM:/) {
                    sub(/^SM:/, "", \$i)
                    print \$i
                }
            }
        }
    ' merged.header.smfixed.sam | sort -u > sm_values.txt

    echo "SM values after rewrite:"
    cat sm_values.txt

    if [[ \$(wc -l < sm_values.txt) -ne 1 ]]; then
        echo "ERROR: expected exactly one SM after header rewrite" >&2
        exit 1
    fi

    if [[ "\$(cat sm_values.txt)" != "${unified_sm}" ]]; then
        echo "ERROR: final SM does not match expected unified SM" >&2
        exit 1
    fi

    echo "=== REHEADER MERGED BAM ==="
    # samtools reheader has no -o option: it writes the new BAM to stdout
    samtools reheader merged.header.smfixed.sam ${preheader_bam} > merged.bam

    echo "=== INDEX FINAL BAM ==="
    # samtools index takes the output index as a positional argument, not -o
    samtools index merged.bam merged.bam.bai

    echo "=== SANITY CHECKS ==="
    samtools quickcheck -v merged.bam
    test -s merged.bam
    test -s merged.bam.bai

    ls -lah merged.bam merged.bam.bai merged.sm_manifest.txt
    """
}


/*
============================================================
STREAM_TEST — can a task read one region of a big BAM straight from S3?
============================================================
The BAM is passed as a plain string (val), NOT a path, so Nextflow does not stage it.
samtools reads s3:// directly, so only the .bai and the byte ranges for the region move.
It needs AWS credentials: it does not know about Batch task roles, so the script fetches
the task's temporary credentials from the container/instance metadata endpoint and exports
them as env vars (never printed). Every stage is logged to stream_test_report.txt so a
failure says where it broke (tool, credentials, index, region read).
============================================================
*/
process STREAM_TEST {
    tag "stream_test"
    container "${params.stream_container}"
    publishDir "${params.outdir}", mode: 'copy'

    input:
        val bam_uri
        val region_bp

    output:
        path "stream_test_report.txt"

    script:
    """
    set -uo pipefail
    REPORT=stream_test_report.txt
    BAM='${bam_uri}'
    BP=${region_bp}
    export AWS_DEFAULT_REGION='${params.stream_aws_region}'
    log() { echo "\$*" | tee -a "\$REPORT"; }
    : > "\$REPORT"

    log "=== STREAM TEST ==="
    log "BAM: \$BAM"
    case "\$BAM" in s3://*) ;; *) log "FAIL: BAM is not an s3:// URI"; exit 1;; esac

    log "=== 1. TOOLS ==="
    samtools --version | head -n 12 | tee -a "\$REPORT"
    for t in curl wget aws; do
        if command -v \$t >/dev/null 2>&1; then log "have \$t"; else log "no \$t"; fi
    done

    log "=== 2. CREDENTIALS ==="
    field() { sed -n "s/.*\\"\$1\\" *: *\\"\\([^\\"]*\\)\\".*/\\1/p" | head -n 1; }
    # fetch: any HTTP method/headers, needs curl (IMDSv2 needs a PUT)
    fetch() { if command -v curl >/dev/null 2>&1; then curl -sS --max-time 10 "\$@"; else return 1; fi; }
    # get: plain GET of one URL with curl or, failing that, wget (enough for the ECS endpoint)
    get() {
        if command -v curl >/dev/null 2>&1; then curl -sS --max-time 10 "\$1"
        elif command -v wget >/dev/null 2>&1; then wget -qO- -T 10 "\$1"
        else echo "neither curl nor wget is available" >&2; return 1; fi
    }
    CREDS=""
    if [ -n "\${AWS_ACCESS_KEY_ID:-}" ]; then
        log "source: environment variables already set"
    elif [ -n "\${AWS_CONTAINER_CREDENTIALS_RELATIVE_URI:-}" ]; then
        log "source: ECS task role (container credentials endpoint)"
        CREDS=\$(get "http://169.254.170.2\${AWS_CONTAINER_CREDENTIALS_RELATIVE_URI}") || log "credential endpoint request failed"
    elif [ -n "\${AWS_CONTAINER_CREDENTIALS_FULL_URI:-}" ]; then
        log "source: AWS_CONTAINER_CREDENTIALS_FULL_URI"
        CREDS=\$(get "\${AWS_CONTAINER_CREDENTIALS_FULL_URI}") || log "credential endpoint request failed"
    else
        log "source: EC2 instance profile (IMDSv2)"
        TOKEN=\$(fetch -X PUT "http://169.254.169.254/latest/api/token" -H "X-aws-ec2-metadata-token-ttl-seconds: 300") || true
        ROLE=\$(fetch -H "X-aws-ec2-metadata-token: \$TOKEN" "http://169.254.169.254/latest/meta-data/iam/security-credentials/") || true
        log "instance role: \${ROLE:-<none>}"
        [ -n "\${ROLE:-}" ] && CREDS=\$(fetch -H "X-aws-ec2-metadata-token: \$TOKEN" "http://169.254.169.254/latest/meta-data/iam/security-credentials/\$ROLE") || true
    fi
    if [ -n "\$CREDS" ]; then
        export AWS_ACCESS_KEY_ID=\$(echo "\$CREDS" | field AccessKeyId)
        export AWS_SECRET_ACCESS_KEY=\$(echo "\$CREDS" | field SecretAccessKey)
        export AWS_SESSION_TOKEN=\$(echo "\$CREDS" | field Token)
        log "credentials expire: \$(echo "\$CREDS" | field Expiration)"
    fi
    if [ -z "\${AWS_ACCESS_KEY_ID:-}" ] || [ -z "\${AWS_SECRET_ACCESS_KEY:-}" ]; then
        log "FAIL: no AWS credentials could be obtained (the container needs curl or wget, or set a different stream_container)"
        exit 1
    fi
    log "credentials: obtained (key id ends ...\${AWS_ACCESS_KEY_ID: -4})"

    log "=== 3. INDEX (reads only the .bai) ==="
    T0=\$(date +%s)
    if ! samtools idxstats "\$BAM" > idxstats.txt 2> idxstats.err; then
        log "FAIL: samtools idxstats could not open the BAM/index:"; cat idxstats.err | tee -a "\$REPORT"; exit 1
    fi
    log "idxstats ok in \$(( \$(date +%s) - T0 ))s"

    # longest contig that has reads (not the busiest: chrM is tiny and extremely deep),
    # and a window of BP bases in its middle
    read CONTIG LEN MAPPED < <(awk '\$1!="*" && \$3>0 {print \$2, \$1, \$3}' idxstats.txt | sort -k1,1nr | head -n 1 | awk '{print \$2, \$1, \$3}')
    START=\$(( LEN / 2 ))
    END=\$(( START + BP ))
    REGION="\${CONTIG}:\${START}-\${END}"
    log "chosen region: \$REGION (contig has \$MAPPED mapped reads)"

    log "=== 4. REGION READ (what one shard would do) ==="
    T0=\$(date +%s)
    if ! samtools view -b "\$BAM" "\$REGION" -o shard.bam 2> view.err; then
        log "FAIL: samtools view of the region failed:"; cat view.err | tee -a "\$REPORT"; exit 1
    fi
    SECS=\$(( \$(date +%s) - T0 ))
    samtools index shard.bam
    samtools quickcheck -v shard.bam && log "shard.bam passes quickcheck"
    log "region read took \${SECS}s"
    log "reads in region: \$(samtools view -c shard.bam)"
    log "shard.bam size: \$(ls -lh shard.bam | awk '{print \$5}')"
    log "tmp disk used by the task dir: \$(du -sh . | cut -f1)"
    log "=== RESULT: streaming works for this task role ==="
    """
}


/*
============================================================
WORKFLOW
============================================================
*/
workflow {
    if( params.stream_test.toString() == 'true' ) {
        def streamUri = (params.stream_bam ?: bamList[0]).toString()
        if( bamList.size() > 1 && !params.stream_bam )
            println "WARNING: stream_test uses only the first of ${bamList.size()} BAMs: ${streamUri}"
        println "STREAM TEST on ${streamUri}"
        STREAM_TEST(streamUri, params.stream_region_bp)
    }
    else {
        MERGE_FLOW()
    }
}

workflow MERGE_FLOW {

    def manifest_lines = bamList.collect { "  - ${it}" }

    if( params.premerged_bam ) {
        println "Skipping merge; using pre-merged BAM: ${params.premerged_bam}"
        preheader_ch = Channel.fromPath(params.premerged_bam.toString(), checkIfExists: true)
    }
    else {
        Channel
            .fromList(bamList)
            .map { file(it) }
            .collect()
            .set { all_bams_ch }

        preheader_ch = MERGE_BAMS(all_bams_ch)
    }

    FIX_SM_HEADER(
        preheader_ch,
        unifiedSM,
        manifest_lines
    )
}