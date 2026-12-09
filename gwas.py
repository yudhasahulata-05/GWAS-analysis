import csv
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.api as sm
from pathlib import Path

# loading dataset
snp_info = []
data = []
dataset_path = Path(__file__).resolve().with_name("example_data.csv")
with dataset_path.open(newline="") as csvfile:
    reader = csv.reader(csvfile, delimiter=',')

    for row in reader:

        snp_info.append(row[0:3])
        data.append(row[3:])
snp_header = snp_info[0]
snp_info = snp_info[1:]

samples = data[0]
data = data[1:]

#casting data to numpy array
snp_info = np.array(snp_info)
data = np.array(data).astype(int)

snp_header = np.array(snp_header)
samples = np.array(samples)

#checking
print(snp_info.shape)
print(data.shape)
print()
print(snp_header.shape)
print(samples.shape)

print("snp_header:")
print(snp_header)
print()

print("samples:")
print(samples[0:3])
print()

print("snp_info:")
print(snp_info[0:5])
print()

print("data:")
print(data[0:5,0:3])
print()

#creating label case and control samples
labels = []

for i in range(len(samples)):
    tmp = samples[i].split("_")
    labels.append(tmp[0])
    
labels = np.array(labels)

print(labels[0:5])

print(np.unique(labels))

#minor allele frequency filtering
first_snp = data[0,:] #grab the first SNP

print(first_snp)

#calculating the total allele copies for each SNP
total_alleles_per_snp = len(samples)*2 #We have 200 samples. Each sample has 2 alleles for each SNP

print(total_alleles_per_snp)

#counting the reference alleles for the first SNP
ref_allele_count = 2 * np.sum(first_snp == 0) + np.sum(first_snp == 1) # could just be total_alleles_per_snp - np.sum(first_snp)
                    #we multiply the 0s by 2 because they represent homozygous reference alleles, while the 1s represent heterozygous alleles which contribute only one reference allele.
print(ref_allele_count)

#counting the alternate alleles for the first SNP
alt_allele_count = 2 * np.sum(first_snp == 2) + np.sum(first_snp == 1) #actually, we could just do total_alleles_per_snp - ref_allele_count :)
print(alt_allele_count)

#calculating the minor allele frequency for the first SNP
maf_first_snp = min(ref_allele_count, alt_allele_count) / total_alleles_per_snp
print(maf_first_snp)

#going through all the SNPs and calculating the MAF for each SNP

maf_threshold = 0.05
total_alleles_per_snp = len(samples)*2


to_keep = []

for i in range(data.shape[0]):

    ref_allele_count = 2 * np.sum(data[i,:] == 0) + np.sum(data[i,:] == 1)
    alt_allele_count = 2 * np.sum(data[i,:] == 2) + np.sum(data[i,:] == 1)

    maf = min(ref_allele_count, alt_allele_count) / total_alleles_per_snp

    if maf >= maf_threshold:
        to_keep.append(True)
    else:
        to_keep.append(False)

to_keep = np.array(to_keep) #cast to numpy array for indexing

filtered_snp_info = snp_info[to_keep,:] 
filtered_data = data[to_keep,:] 
#keeping only the SNPs that pass the MAF threshold

print("shape checks:")
print(filtered_snp_info.shape)
print(filtered_data.shape)
print()

print(f"Percent kept: {filtered_data.shape[0] / data.shape[0] * 100}")

###GWAS
# Check the first SNP
encoded_labels = np.where(labels == "zombie", 1, 0)

print(encoded_labels)

#pull out the first SNP (sanity check)
first_snp = filtered_data[0,:] #filtered_data in line 114
print(first_snp)

#calculating the logistic regression for the first SNP
X = sm.add_constant(first_snp)
result = sm.Logit(encoded_labels, X).fit(disp=False)

print(result.summary())

p_value = result.pvalues[1] # p‑value for the SNP term

print(p_value)

##for loop to all SNPs
p_values = []

for i in range(filtered_data.shape[0]):
    
    snp_genotypes = filtered_data[i, :]

    X = sm.add_constant(snp_genotypes.astype(float))
    result = sm.Logit(encoded_labels, X).fit(disp=False)

    if result.mle_retvals["converged"]:
        p_value = result.pvalues[1]
        p_values.append(p_value)

    else:
        p_value = 1.0 # model didn't converge on an answer, so p_value isn't reliable. we'll assign the highest (least-significant) p_value
        p_values.append(p_value)

p_values = np.array(p_values)

print(np.sum(np.isnan(p_values))) # should be 0
print(p_values[0:5])

#bonferroni correction
p_value_bonf = p_values * len(p_values)
significant_snps = filtered_snp_info[p_value_bonf <= 0.05, :]
print(filtered_snp_info[p_value_bonf <= 0.05, :])

#Manhattan plotting
filtered_snp_chromosomes = []
filtered_snp_positions = []


for i in range(filtered_snp_info.shape[0]):
    
    snp_position = filtered_snp_info[i,0]
    
    chromosome, position = snp_position.split(":")
    
    chromosome = chromosome.replace('chr', '')
    
    chromosome = int(chromosome)
    position = int(position)
    
    
    filtered_snp_chromosomes.append(chromosome)
    filtered_snp_positions.append(position)
    
    
filtered_snp_chromosomes = np.array(filtered_snp_chromosomes)
filtered_snp_positions = np.array(filtered_snp_positions)

#-log10(p-values)
neg_log_p_values = -np.log10(p_values)

#plotting
snp_data = np.column_stack((filtered_snp_chromosomes, filtered_snp_positions, neg_log_p_values))

# Sort the data by chromosome and position
snp_data = snp_data[np.lexsort((snp_data[:, 1], snp_data[:, 0]))]

# Compute cumulative positions
cumulative_positions = np.zeros_like(filtered_snp_positions)
chromosome_offsets = {}
midpoints = []

current_offset = 0
for chromosome in np.unique(filtered_snp_chromosomes):
    chrom_mask = filtered_snp_chromosomes == chromosome
    chromosome_offsets[chromosome] = current_offset
    cumulative_positions[chrom_mask] = filtered_snp_positions[chrom_mask] + current_offset
    midpoints.append((current_offset + np.max(cumulative_positions[chrom_mask])) / 2)
    current_offset += np.max(filtered_snp_positions[chrom_mask]) + 1  # Add a buffer between chromosomes

# Prepare the Manhattan plot
plt.figure(figsize=(12, 6))

# Define colors for different chromosomes
colors = ['#1f77b4', '#ff7f0e']

# Plot each chromosome with alternating colors and smaller dots
dot_size = 10  # Adjust this value to change the size of the dots
current_chromosome = 1
for chromosome in np.unique(snp_data[:, 0]):
    chrom_mask = snp_data[:, 0] == chromosome
    plt.scatter(cumulative_positions[chrom_mask], snp_data[chrom_mask, 2], c=colors[current_chromosome % 2], s=dot_size, label=f'Chromosome {chromosome}')
    current_chromosome += 1

# Add chromosome labels at midpoints
plt.xticks(midpoints, np.unique(filtered_snp_chromosomes))

# Add significance line
sig_thresh = -np.log10(0.05/filtered_data.shape[0])
plt.axhline(y=sig_thresh,
            color='grey',
            linestyle='--',
            linewidth=1,
            alpha=0.4)

# Add labels and title
plt.xlabel('Chromosome')
plt.ylabel('-log10(p-value)')
plt.title('Manhattan Plot of GWAS Results')
# plt.legend()

# Show the plot
output_dir = Path(r"......")
output_dir.mkdir(parents=True, exist_ok=True)

plt.savefig(output_dir / "manhattan_plot.pdf")