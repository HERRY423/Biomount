#!/bin/sh
# Compile a local PF4J development plugin against the installed Nextflow distribution.
set -eu
: "${NXF_HOME:?Specify a local Nextflow home}"
dist=${1:?Specify the full Nextflow 25.10.4 distribution executable}
plugin="$NXF_HOME/plugins/nf-biomount-0.1.0"
mkdir -p "$NXF_HOME/plugins"
mkdir "$plugin"
mkdir -p "$plugin/classes/META-INF"
java -cp "$dist" org.codehaus.groovy.tools.FileSystemCompiler -d="$plugin/classes" \
    "$(dirname "$0")/src/main/groovy/biomount/"*.groovy
printf '%s\n' biomount.BiomountFactory > "$plugin/classes/META-INF/extensions.idx"
cat > "$plugin/classes/META-INF/MANIFEST.MF" <<'EOF'
Manifest-Version: 1.0
Plugin-Id: nf-biomount
Plugin-Class: biomount.BiomountPlugin
Plugin-Version: 0.1.0
Plugin-Requires: >=25.10.4
Plugin-Provider: Biomount contributors
EOF
