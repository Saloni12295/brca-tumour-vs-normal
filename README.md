# Which genes change in breast cancer?

I wanted to see which genes behave differently in a breast tumour compared with normal breast tissue. I used RNA-seq counts from TCGA (TCGA-BRCA), taken from the GDC portal.

I picked 20 patients who had both a tumour and a normal sample, so 40 samples. Comparing a person with themselves removes a lot of the natural differences between people.

## What I did

- Joined the 40 count files into one table.
- Removed genes with very few reads (kept those with 10 or more reads in at least 20 samples). 20,779 genes were left.
- Ran PyDESeq2 (0.7.0) with `~ patient + condition`. The original method is usually run in R, but I used the Python version.
- Took genes with adjusted p-value below 0.05 and sorted them by log2 fold change.
- Made a volcano plot.

## What I found

![Volcano plot](results/volcano.png)

Red genes are higher in tumour and blue genes are lower. The higher a dot, the stronger the evidence.

I read up on three of them:

**COL10A1** was about 160 times higher in tumours, and had the strongest evidence of all. It makes a type of collagen. A [2022 study](https://www.pubmed.gov/36281404/) linked high levels to advanced stage and poorer survival.

**MMP11** was about 80 times higher. It belongs to a family of enzymes that remodel the tissue around cells. It seems to come mainly from the supporting cells around the tumour, not only the cancer cells ([2024 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10913243/)).

**WIF1** was about 35 times lower. It normally holds back the Wnt growth signal. [Ai et al. (2006)](https://typeset.io/pdf/inactivation-of-wnt-inhibitory-factor-1-wif1-expression-by-1nrkhq2y44.pdf) found it is often switched down in breast tumours through methylation. I did not measure methylation myself.

## Things to keep in mind

This shows which genes differ, not which ones cause cancer. I used only 20 patients and mixed all breast cancer subtypes together. Normal breast also has a lot of fat, so some "lower in tumour" genes may just reflect fewer fat cells.

## Running it

    pip install pydeseq2 adjustText matplotlib pandas
    python my_analysis.py

The script downloads the count files if they are missing.

I took help from an AI assistant for the code and wording.
