#!/usr/bin/env perl

use Data::Dumper;
use Getopt::Long;
use Pod::Usage;
use File::Basename qw( fileparse );
my $printhelp = 0;
my %manifest = ();
#################
#### EXAMPLE ####
#################
# STUDY   PRJEB77742
# SAMPLE  SAMEA114562287
# RUN_REF ERR13374505
# ASSEMBLYNAME    ibLobSubt1.1
# ASSEMBLY_TYPE   isolate
# COVERAGE        46
# PROGRAM NEXTDENOVO, HYPO, PURGE_DUPS, YAHS
# PLATFORM        ONT, Illumina, omniC
# MINGAPLENGTH    100
# MOLECULETYPE    genomic DNA
# FASTA   ibLobSubt1_v8.curated_primary.mt.scrubbed.fa.gz
# CHROMOSOME_LIST ibLobSubt1.1.chromosome.mt.list.tsv.gz
# UNLOCALISED_LIST        ibLobSubt1.1.unlocalized.tsv.gz 
$manifest{ASSEMBLY_TYPE}='isolate';
$manifest{PLATFORM}='ONT, Illumina, Omni-C';
$manifest{PROGRAM}='HIFIASM, YAHS';
$manifest{MINGAPLENGTH}='100';
$manifest{MOLECULETYPE}='genomic DNA';
my $assembler = 'HIFIASM, YAHS';
my $assembly_fasta = 0;
my $chrlist = 0;
my $unlocs = 0;
my $coverage = 0;
my $hic_protocol = "Omni-C";
my $species = 0;
my $name = 0;
my $mito_fasta = 0;
my $biosample = 0;
my $given_assembly_project = 0;
my $given_runs = 0;
my $assembly_project = 0;
my $runstring = '';
my $pb = 0;
my $LR_PLATFORM = "OXFORD_NANOPORE";
my $man = 0;
my $help = 0;

# Site settings: option > environment variable > default (CNAG assembly team)
my $software     = $ENV{ASSEMBLY_SOFTWARE} // '/groups/assembly/software';
my $gfastats_env = $ENV{GFASTATS_ENV};     # default: <software>/conda/gfastats-1.3.11
my $java_env     = $ENV{JAVA_ENV};         # default: <software>/conda/JAVA
my $webin_cli    = $ENV{WEBIN_CLI_JAR};    # default: <software>/src/Webin-Cli/webin-cli-11.0.0.jar
my $webin        = $ENV{WEBIN_ACCOUNT} // 'CNAG';
my $center       = $ENV{WEBIN_CENTER}  // 'CNAG';
my $umbrella     = $ENV{ENA_UMBRELLA}  // 'PRJEB61747';

GetOptions(
    'name:s' => \$name,
	'assembly|fasta|fa|f:s' => \$assembly_fasta,
    'MT|mito|mt|m:s' => \$mito_fasta,
	'chr:s' => \$chrlist,
#	'unlocs|unloc|u:s' => \$unlocs,
    'cov:s' => \$coverage,
    'assembler:s' => \$assembler,
    'species:s' => \$species,
    'hic:s' => \$hic_protocol,
    'sample:s' => \$biosample,
    'project:s' => \$given_assembly_project,
    'runs:s' => \$given_runs,
    'hifi|pb|pacbio' => \$pb,
    'webin=s' => \$webin,
    'software=s' => \$software,
    'gfastats-env=s' => \$gfastats_env,
    'java-env=s' => \$java_env,
    'webin-cli=s' => \$webin_cli,
    'center=s' => \$center,
    'umbrella=s' => \$umbrella,
    'help|h|?' => \$help,
) or pod2usage(2);

pod2usage(-exitval => 0, -verbose => 1) if $help;
$software =~ s{/+$}{};
$gfastats_env //= "$software/conda/gfastats-1.3.11";
$java_env     //= "$software/conda/JAVA";
$webin_cli    //= "$software/src/Webin-Cli/webin-cli-11.0.0.jar";
my @missing = grep { defined } (
    $name           ? undef : '-name',
    $assembly_fasta ? undef : '-assembly',
    $coverage       ? undef : '-cov',
    $species        ? undef : '-species',
    $biosample      ? undef : '-sample',
);
pod2usage(-exitval => 2, -verbose => 0, -message => "Missing: @missing (see -help)\n") if @missing;



$manifest{ASSEMBLYNAME}=$name;
$manifest{COVERAGE}=$coverage;

if ($pb){ $LR_PLATFORM = "PACBIO"; }
# get sample and runs from https://genomes.cnag.cat/erga-stream/ena_runs/
# get project from 
if (system("command -v gfastats >/dev/null 2>&1")){
    die "gfastats not found. First run:\nconda activate $gfastats_env\n(or set -gfastats-env or \$GFASTATS_ENV if it is installed elsewhere)\n";
}
die "$mito_fasta doesn't exist" if $mito_fasta and ! -e $mito_fasta;
die "$assembly_fasta doesn't exist" if $assembly_fasta and ! -e $assembly_fasta;
#die "$chrlist doesn't exist" if $chrlist and ! -e $chrlist;
$manifest{ASSEMBLYNAME}=$name;

print STDERR "Finding study, runs and samples...\n";
if ($given_assembly_project){
    $assembly_project = $given_assembly_project;
}else{
    $assembly_project = `curl -X 'GET'   'https://www.ebi.ac.uk/ena/portal/api/search?result=study&query=study_tree%28$umbrella%29&limit=0&includeMetagenomes=true'   -H 'accept: */*' | grep assembly | grep -v alternate | grep "$species" | cut -f 1 `;
    chomp $assembly_project;
}
print STDERR "WARNING: no assembly study for '$species' under $umbrella; give it with -project\n" if $assembly_project eq '';
print "$assembly_project\n";
$manifest{STUDY}=$assembly_project;
if ($given_runs){
    $runstring = $given_runs;
}else{
    my $data_project = `curl -X 'GET'   'https://www.ebi.ac.uk/ena/portal/api/search?result=study&query=study_tree%28$umbrella%29&limit=0&includeMetagenomes=true'   -H 'accept: */*' | grep data | grep "$species" | cut -f 1 `;
    chomp $data_project;
    print "$data_project\n";

    my $runfetchcmd = "curl -X 'GET' 'https://www.ebi.ac.uk/ena/portal/api/search?query=study_tree%28$data_project%29&result=read_run&fields=instrument_platform,run_accession,sample_accession&limit=0' | grep $LR_PLATFORM | ";
    print "$runfetchcmd\n";
    open RUNS, $runfetchcmd or die $!;
    my @runs = ();
    my %samples = ();
    my $linecount = 0;
    while (my $line = <RUNS>) {
        $linecount++;
        chomp $line;
        my @fields = split ' ',$line;
        if ($fields[0] =~/^ERR/){
            print STDERR $fields[0],"\n";
            push @runs, $fields[0];
            $samples{$fields[2]}++;
        }
    }
    if ($linecount < 1 || not scalar @runs){
        $runstring = '';
        print STDERR "WARNING: no runs found\n";
    }else{
        $runstring = join(",",@runs);
    }
}

if($biosample){
    $manifest{SAMPLE} = $biosample;
}else{
    print STDERR "WARNING: more than one sample found; should use specimen-level biosample or create a virtual sample first\n" if keys %samples > 1;
    $manifest{SAMPLE} = join(",",keys %samples);
}

$manifest{RUN_REF} = $runstring;
$manifest{PROGRAM}= uc($assembler);

if ($pb){
    $manifest{PLATFORM}= 'PacBio HiFi, '.$hic_protocol;
}else{
    $manifest{PLATFORM}= 'ONT, Illumina, '.$hic_protocol;
}
my $mingap = 1;
if ($assembly_fasta !~/fasta/){
    my $rename = $assembly_fasta;
    $rename =~ s/fa/fasta/;
    `ln -s $assembly_fasta $rename`;
    $mingap = `gfastats $rename | grep 'Smallest gap' | sed 's/.*: //'`;
    unlink($rename);
}else{
    $mingap = `gfastats $assembly_fasta | grep 'Smallest gap' | sed 's/.*: //'`;
}
chomp $mingap;
$manifest{MINGAPLENGTH}=$mingap;

# 2. Create the qqGluDors1.3.chromosome.list.txt.gz: 
# grep -v unloc qqGluDors1.3.chromosome.list.csv | sed 's/,/\t/g' | sed 's/yes/Linear-Chromosome/' > qqGluDors1.3.chromosome.list.txt 
# echo -e  "qqGluDors_MT\tMT\tCircular-Chromosome\tMitochondrion" >> qqGluDors1.3.chromosome.list.txt 
# gzip qqGluDors1.3.chromosome.list.txt 
if ($chrlist){
    `grep -v unloc $chrlist | sed 's/,/\t/g' | sed 's/yes/Linear-Chromosome/' > $name.chromosome.list.txt`;
}
die "$assembly_fasta cannot be named $name.asm.fa.gz\n" if $assembly_fasta eq "$name.asm.fa.gz";
die "$chrlist cannot be named $name.asm.fa.gz\n" if $chrlist eq "$name.chromosome.list.txt";
if ($mito_fasta){
    # The sequence name is the first word of the header; the description after it
    # (e.g. "mitochondrion, complete genome, circular") must not reach the chromosome list.
    my $mt_name = `gzip -cdf $mito_fasta | head -n 1`;
    chomp $mt_name;
    $mt_name =~ s/^>\s*//;
    $mt_name =~ s/\s.*//;
    die "no FASTA header found in $mito_fasta\n" if $mt_name eq '';
    `( gzip -cdf $assembly_fasta; gzip -cdf $mito_fasta ) | sed '/^>/s/^> */>/; /^>/s/[[:space:]].*//' | gzip -c --fast  > $name.asm.fa.gz`;# if ! -e "$name.asm.fa.gz";
    print STDERR "Found mitogenome: $mt_name\n";
    open CHRLIST, ">>", "$name.chromosome.list.txt" or die "couldn't write $name.chromosome.list.txt: $!\n";
    print CHRLIST "$mt_name\tMT\tCircular-Chromosome\tMitochondrion\n";
    close CHRLIST;
}else{
    `gzip -cdf $assembly_fasta | sed '/^>/s/^> */>/; /^>/s/[[:space:]].*//' | gzip -c --fast > $name.asm.fa.gz`;# if ! -e "$name.asm.fa.gz";
}
$manifest{FASTA} = "$name.asm.fa.gz";

`gzip -f $name.chromosome.list.txt`;
if($chrlist){
    $manifest{CHROMOSOME_LIST} = "$name.chromosome.list.txt.gz";
}


$unlocs = `grep -c unloc $chrlist`;
#| gzip > qqGluDors1.3.unlocalized.txt
chomp $unlocs;
print STDERR "$unlocs unlocs found\n";
if (scalar $unlocs){
    `grep unloc $chrlist | sed 's/,/\t/g' | cut -f 1,2 | gzip -c > $name.unlocalized.txt.gz `;
    $manifest{UNLOCALISED_LIST} = "$name.unlocalized.txt.gz";
}
# 3. Create the qqGluDors1.3.unlocalized.txt.gz: 
# grep unloc qqGluDors1.3.chromosome.list.csv | sed 's/,/\t/g' | cut -f 1,2 > qqGluDors1.3.unlocalized.txt 
# gzip qqGluDors1.3.unlocalized.txt 

print STDERR $manifest{ASSEMBLYNAME},"\n";
print_manifest(\%manifest);



sub print_manifest{
    my $mani = shift;
    open MANIFEST, ">".$mani->{ASSEMBLYNAME}.".assembly_manifest.txt" or die("couldn't write manifest\n");
    foreach my $k (qw(STUDY SAMPLE RUN_REF ASSEMBLYNAME ASSEMBLY_TYPE COVERAGE PROGRAM PLATFORM MINGAPLENGTH MOLECULETYPE FASTA CHROMOSOME_LIST UNLOCALISED_LIST)){
        print MANIFEST "$k\t".$mani->{$k}."\n";
        print STDERR "$k\t".$mani->{$k}."\n";
    }
    close MANIFEST;
    `mkdir -p submit`;
    my $manifestfile = $mani->{ASSEMBLYNAME}.".assembly_manifest.txt";
    print "Now check your manifest for errors, then run:\nconda activate $java_env\n";
    print STDERR "WARNING: $webin_cli not found; set -webin-cli or \$WEBIN_CLI_JAR\n" if ! -e $webin_cli;
    # The password is never printed: the command reads it from the credentials file when it runs.
    my $conf = webin_conf($webin);
    my $user = webin_user($conf);
    if (!$user){
        print STDERR "WARNING: no username and password found in $conf (see -webin in the help); create it before submitting\n";
        $user = 'Webin-XXXX';
    }
    print "WEBIN_PASSWORD=\"\$(awk '\$1==\"password:\"{print \$2}' '$conf')\" java -jar '$webin_cli' -context genome -userName $user -passwordEnv WEBIN_PASSWORD -manifest $manifestfile -centerName '$center'  -outputDir submit -submit \n";

}

# -webin NAME means ~/.ena/NAME.yaml; anything with a slash or ending in .yaml is a path
sub webin_conf{
    my $w = shift;
    return $w if $w =~ m{/} || $w =~ /\.ya?ml$/;
    return "$ENV{HOME}/.ena/$w.yaml";
}

# username in the credentials file, or '' unless both username and password are there
sub webin_user{
    my $conf = shift;
    my %c = ();
    open my $fh, "<", $conf or return '';
    while (my $line = <$fh>){
        $c{$1} = $2 if $line =~ /^(username|password):\s*(\S+)/;
    }
    close $fh;
    return ($c{username} && $c{password}) ? $c{username} : '';
}

__END__

=head1 NAME

assembly_manifest.pl - Create an ENA assembly manifest file

=head1 SYNOPSIS

assembly_manifest.pl -name I<name> -assembly I<fasta> -cov I<cov> -species I<species> -sample I<biosample> [options]

Example:

  assembly_manifest.pl -name rPsaAlg3.1 -assembly rPsaAlg3.1.fa.gz -MT rPsaAlg3_MT.fa \
      -chr rPsaAlg3.1.chromosome.list.csv -cov 60 -species "Psammodromus algirus" \
      -sample SAMEAXXXXXXX -project PRJEBXXXXX -runs ERRXXXXXXX,ERRXXXXXXX

=head1 OPTIONS

=head2 Required options

=over 8

=item B<-name> I<name>

Assembly name, e.g. C<mHomSap1.1>. Also the prefix of the output files.

=item B<-assembly>, B<-fasta>, B<-fa>, B<-f> I<fasta>

Nuclear assembly FASTA file, plain or gzipped. It cannot be called I<name>.asm.fa.gz,
which is the output.

=item B<-cov> I<cov>

Coverage (integer) by unfiltered long reads.

=item B<-species> I<"binomial species">

Species name in quotes, e.g. C<"Homo sapiens">.

=item B<-sample> I<biosample>

BioSample accession of the long reads.

=back

=head2 Other options

=over 8

=item B<-chr> I<chromosome.list.csv>

Chromosome list written by pretext-to-tpf. Without it the manifest has no
CHROMOSOME_LIST, so give it whenever you use B<-MT>.

=item B<-MT>, B<-mito>, B<-mt>, B<-m> I<mito.fa>

Mitogenome FASTA file, plain or gzipped, with one circular sequence. The first word
of its header is the sequence name; the rest of the header is dropped.

=item B<-project> I<accession>

Assembly study. Default: looked up by species under the umbrella (B<-umbrella>).

=item B<-runs> I<accessions>

Run accessions, comma-separated. Default: looked up by species under the umbrella.

=item B<-hifi>, B<-pb>, B<-pacbio>

The assembly is based on PacBio HiFi reads. Default: Nanopore.

=item B<-assembler> I<programs>

List of assembly programs. Default: C<HIFIASM, YAHS>.

=item B<-hic> I<protocol>

Hi-C protocol. Default: C<Omni-C>.

=item B<-help>, B<-h>, B<-?>

Show this help and exit.

=back

=head2 Site options

The defaults are for the CNAG assembly team. Other groups can give these options, or
set the environment variables once, for instance in F<~/.bashrc>. An option wins over
its variable.

=over 8

=item B<-webin> I<NAME or file>, $WEBIN_ACCOUNT

ENA Webin credentials used in the printed submission command: C<NAME> stands for
F<~/.ena/NAME.yaml>, or give the path of a file. Default: C<CNAG>. The file has two
lines, without quotes, and should be readable only by you (C<chmod 600>):

  username: Webin-XXXX
  password: ...

=item B<-center> I<name>, $WEBIN_CENTER

Centre name of the submission. Default: C<CNAG>.

=item B<-umbrella> I<accession>, $ENA_UMBRELLA

Umbrella project searched for the study and the runs. Default: C<PRJEB61747>.

=item B<-software> I<directory>, $ASSEMBLY_SOFTWARE

Software directory that the next three defaults start from. Default:
F</groups/assembly/software>.

=item B<-gfastats-env> I<conda environment>, $GFASTATS_ENV

Path or name. Default: F<conda/gfastats-1.3.11> in the software directory. Only shown
when gfastats is not on the PATH.

=item B<-java-env> I<conda environment>, $JAVA_ENV

Path or name. Default: F<conda/JAVA> in the software directory.

=item B<-webin-cli> I<jar>, $WEBIN_CLI_JAR

Default: F<src/Webin-Cli/webin-cli-11.0.0.jar> in the software directory.

=back

=head1 DESCRIPTION

B<assembly_manifest.pl> writes the manifest and the files it names (FASTA, chromosome
list, unlocalised list) for submitting an assembly to the ENA, and prints the
webin-cli command to submit it. It submits nothing itself. Needs gfastats on the PATH.

=cut
