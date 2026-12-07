# Synthetic hematology fixture

This sample uses controlled software-test responses, including an invented transcript and an eight-residue FASTA. The live example project is examples/hematology.project.json.

Run these commands from the extracted project root.

~~~sh
python -m biomount verify sample/ea83fc2b7d43ff8300ba2675e1d3c5f526eace229877e7c42c3009e671bada33 --expect ea83fc2b7d43ff8300ba2675e1d3c5f526eace229877e7c42c3009e671bada33
python -m biomount read --snapshot sample/ea83fc2b7d43ff8300ba2675e1d3c5f526eace229877e7c42c3009e671bada33 evidence.json
python -m biomount read --snapshot sample/ea83fc2b7d43ff8300ba2675e1d3c5f526eace229877e7c42c3009e671bada33 protein/P68871/sequence.fasta
~~~
