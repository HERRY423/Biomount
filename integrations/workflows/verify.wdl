version 1.2

task biomount_verify {
    input {
        env Directory baseline
        env Directory current
        env File rules
    }
    command <<<
        set -eu
        umask 077
        bm claim --baseline "$baseline" --current "$current" --rules "$rules" --out proof
        bm claim --baseline "$baseline" --current "$current" --rules "$rules" --verify proof > summary.json
    >>>
    output {
        Directory evidence = "proof"
        File summary = "summary.json"
    }
}
