# Practical NGS processing and Analysis
Oscar Paniello

## 1. Perform differential expression analysis between brain and liver using the EdgeR. Present results using a heatmap with hierarchical clustering in rows and columns and colored classification of differentially expressed genes (DEGs), i.e. overexpressed in brain versus liver and the other way around.

The differential expression analysis performed gives us a total of 118 overexpressed genes in Brain x Liver and a total of 107 overexpressed genes in Liver x Brain.

In the heatmap we can clearly see the different tissue due the differential expressed genes. 

![heatmap brain_x_liver-1](https://user-images.githubusercontent.com/62522202/84072374-5eade300-a9cf-11ea-91b5-d2179aa0cd1c.png)

## 2. Perform gene ontology enrichment analysis of the two sets of DEGs using the commandline wrapper of GOstats R package for biological processes. Plot results using anygraphical representation and discuss results.

### Gene ontology enrichment analysis: Liver x Brain (REVIGO)
![revigo_treemap-1](https://user-images.githubusercontent.com/62522202/84083266-97ef4e80-a9e1-11ea-9b65-1f55d5be2d54.png)

In this scheme we can see that the we have a lot of different metabolic processes:
The main part of it is about the negative regulation of hemostasis. We can also see an enriched pathway of acylglycerol catabolism. Liver has a important function in the fatty acid catabolism to obtain energy. In the other enriched pathways we can see different regulation, activation and transport processes. We have to keep in mind that the samples are from mouse embryo so the presence of different active pathways is normal for the developing of the organism.

### Gene ontology enrichment analysis: Brain x Liver (REVIGO)
![brainxliver-1](https://user-images.githubusercontent.com/62522202/84162519-c23c1d00-aa70-11ea-83d1-2f7052c5cdf5.png)

In this case overexpressed genes in brain are divided mainly in tho enriched pathways: Head development and positive regulation of nucleic acid-templated transcription. 

## 3.Analyze differential splicing using SUPPA between brain and liver for skipping exon,intron retention, mutually exclusive exon and alternative first exon. Plot top results using heatmaps. Different thresholds may be chosen for each event type.

In this part for each of the differential splicing analysis we had to choose a different value for the dPSIs thresholds. The p-value for all of them is 0.05.

* Skipping Exons (SE): In this case we apply a dPSI threshold of 0.5. In the heatmap we can clearly see the difference between tissues. 
![heatmapSE-1](https://user-images.githubusercontent.com/62522202/84165863-77240900-aa74-11ea-928c-d5f2cbf72545.png)

* Mutually Exclusive Exon (MX): In this case we apply a dPSI threshold of 0.3 because applying a higher restriction like 0.5 we can't obtain any result. In this case we can still see some differences but is not as clear as the previous case. 
![heatmapMX-1](https://user-images.githubusercontent.com/62522202/84165910-84d98e80-aa74-11ea-8b53-8734dbee4fa4.png)

* Intron retention (RI): In this case we had the same problem applying a threshold of 0.5 so we used a 0.3. We can still see different clusters respect tissues.
![heatmapRI-1](https://user-images.githubusercontent.com/62522202/84165940-8f942380-aa74-11ea-9952-364466a7c8ad.png)

* Alternative First Exon (AF): In the last case we used a dPSI threshold of 0.5. In this case the different between tissues is very high and well clustered. 
![heatmapAF-1](https://user-images.githubusercontent.com/62522202/84165984-9fac0300-aa74-11ea-8199-49d2e37113fe.png)

## 4.Find H3K4me3 peaks shared by brain and liver and the ones exclusively found in each tissue using the narrow peaks found in /tutorial/results using bedtools intersect. Show results using a bar plot colored by the color code used during the hands-on. Palette is available at /tutorial/palettes/palTissue.txt. Any color may be chosen for shared peaks.

![peaksbarplot-1](https://user-images.githubusercontent.com/62522202/84166516-4a242600-aa75-11ea-9392-237bd4516d3c.png)

## 5.Create a BED file of 200bp up/downstream TSS of genes and overlap DEGs (step 1)with the 3 sets of H3K4me3 peaks classified in the previous step (4). Show three examples in the UCSC genome browser, including RNA-seq, ChIP-seq and ATAC-seqtracks. Ideally, one example of each peak set (i.e. shared peak, peak exclusively called in brain and peak exclusively called in liver). Discuss the integration of the three datasets in the TSS of the selected cases.

**Brain Exclusive: ankyrin 3** (Ank3: chr10:69,536,741-69,537,178). We can clearly see that the gene is expressed in brain but not in liver. Also we see peaks of H3K4me3 in both of the tissues but in brain is higher and constant. In the ATAC-seq data happens the same, we can see peaks of open chromatin in both tissues but in Brain is higher and constant.
![UCSC5](https://user-images.githubusercontent.com/62522202/84324740-732ddf00-ab79-11ea-810f-682962e7d56a.png)

**Liver Exclusive: sialophorin** (Spn: chr7:127,135,405-127,138,315). In this case we see some expression in Brain but not in the whole gene. In Liver we see a higher and constant expression of the gene. We can also see a higher H3K4me3 peaks in TSS of liver. Also in the case of ATAC-seq data.
![UCSC4](https://user-images.githubusercontent.com/62522202/84324612-3cf05f80-ab79-11ea-9604-b39dd4962e01.png)

**Shared Peak:  cyclin-dependent kinase 19** (Cdk19: chr10:40,348,124-40,351,315). In the last case we see a clear example of a gene expressed in both tissues. The levels of expression, open chromatin and H3K4me3 peaks are very similar.
![UCSC3](https://user-images.githubusercontent.com/62522202/84324513-17fbec80-ab79-11ea-829f-f9b22bc39ad9.png)

## 6.Show two examples of alternative first exons in the UCSC genome browser, includingRNA-seq, ChIP-seq and ATAC-seq tracks. Discuss the integration of the three datasetsin the TSS of the selected cases.

**phosphofructokinase** (Pfkm: chr15:98108471-98132447). In this gene we can see different splicing events and we clearly see that in brain there is an exon expressed first while in liver the first exon expressed is the second one. 
![UCSC2](https://user-images.githubusercontent.com/62522202/84324422-f3077980-ab78-11ea-8f7e-a1861fea07bb.png)

**3-hydroxybutyrate dehydrogenase** (Bdh1: chr16:31422297-31458901). This other gene is a better exemple of alternative first exon. We can see in brain that the first exon is the second one while in liver it's the second.
![UCSC1](https://user-images.githubusercontent.com/62522202/84324273-b76caf80-ab78-11ea-8f30-3e246d3a0a69.png)
 