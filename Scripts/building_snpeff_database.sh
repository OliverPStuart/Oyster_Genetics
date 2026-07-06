### Building snpEff database for Salmo salar v3.1

# Download snpeff
cd ~
wget https://snpeff.blob.core.windows.net/versions/snpEff_latest_core.zip
unzip snpEff_latest_core.zip

# Download gffread
#cd ~
#git clone https://github.com/gpertea/gffread
#cd gffread
#make release
#cd ..

# Add O. edulis to snpEff config file
cd snpEff
echo "# Ostreae edulis xbOstEdul1.1" >> snpEff.config
echo "xbOstEdul1.1.genome: Ostreae edulis" >> snpEff.config
echo "" >> snpEff.config

# Make data folder and download genome and annotation
mkdir -p data
mkdir data/xbOstEdul1.1
cd data/xbOstEdul1.1

wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/568/905/GCF_947568905.1_xbOstEdul1.1/GCF_947568905.1_xbOstEdul1.1_genomic.fna.gz
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/568/905/GCF_947568905.1_xbOstEdul1.1/GCF_947568905.1_xbOstEdul1.1_genomic.gff.gz
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/568/905/GCF_947568905.1_xbOstEdul1.1/GCF_947568905.1_xbOstEdul1.1_cds_from_genomic.fna.gz
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/568/905/GCF_947568905.1_xbOstEdul1.1/GCF_947568905.1_xbOstEdul1.1_protein.faa.gz

mv GCF_947568905.1_xbOstEdul1.1_genomic.fna.gz sequences.fa.gz
mv GCF_947568905.1_xbOstEdul1.1_genomic.gff.gz genes.gff.gz
mv GCF_947568905.1_xbOstEdul1.1_cds_from_genomic.fna.gz cds.fa.gz
mv GCF_947568905.1_xbOstEdul1.1_protein.faa.gz protein.fa.gz

gunzip sequences.fa.gz
gunzip genes.gff.gz
gunzip cds.fa.gz
gunzip protein.fa.gz

# Get cds and proteins from the  annotation
~/gffread/gffread -g sequences.fa -x cds.fa genes.gff
~/gffread/gffread -g sequences.fa -y protein.fa genes.gff

# Build database
cd ~/snpEff
java -Xmx3g -jar snpEff.jar build -gff3 -v xbOstEdul1.1

# Should take 5-10 minutes
