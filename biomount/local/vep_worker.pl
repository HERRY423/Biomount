use strict;
use warnings;
use JSON::PP;
use File::Temp qw(tempdir);
use Bio::EnsEMBL::VEP::Runner;
use Bio::EnsEMBL::VEP::Parser;
use Bio::EnsEMBL::VEP::Constants;

# Keep a single initialized cache, output factory and FASTA adaptor. A fresh
# parser per message gives each finite VCF batch its own EOF and line numbers.
my ($cache_dir, $fasta, $settings, $warm_regions) = @ARGV;
my $json = JSON::PP->new->utf8;
my $options = $json->decode($settings);
my $header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
my $config_dir = tempdir(CLEANUP => 1);
delete @ENV{grep { /^VEP_/ } keys %ENV};
my $runner = Bio::EnsEMBL::VEP::Runner->new({
    %$options, offline => 1, cache => 1, dir => $config_dir, dir_cache => $cache_dir, fasta => $fasta,
    input_data => $header, output_format => 'json',
});
$| = 1;
$runner->init();
$runner->get_OutputFactory;
# Prime the same in-memory feature cache VEP uses for a normal batch. No variant
# or annotation result is manufactured. Skip indexed sources and large blocks.
my $regions = $json->decode($warm_regions || '{}');
my $budget = 8 * 1024 * 1024;
for my $source (@{$runner->get_all_AnnotationSources}) {
    next unless $source->isa('Bio::EnsEMBL::VEP::AnnotationSource::Cache::BaseSerialized')
             || ref($source) eq 'Bio::EnsEMBL::VEP::AnnotationSource::Cache::Variation';
    my $size = $runner->param('cache_region_size') or next;
    for my $chrom (sort keys %$regions) {
        for my $range (@{$regions->{$chrom}}) {
            for my $bin (int(($range->[0]-1)/$size) .. int(($range->[1]-1)/$size)) {
                my $file = $source->get_dump_file_name($chrom, $bin*$size+1, ($bin+1)*$size);
                next unless defined($file) && -f $file;
                my $bytes = -s $file;
                next if $bytes > $budget;
                $budget -= $bytes;
                $source->get_features_by_regions_uncached([[$chrom, $bin]]);
            }
        }
    }
}
my $version = join('.', $Bio::EnsEMBL::VEP::Constants::VEP_VERSION,
                         $Bio::EnsEMBL::VEP::Constants::VEP_SUB_VERSION);
# Inspect the running worker without sending packets or reading sample data.
my $netns = readlink("/proc/self/ns/net");
my $interfaces;
if (open my $dev, '<', '/proc/net/dev') {
    $interfaces = 0;
    while (<$dev>) {
        $interfaces++ if /^\s*([^:\s]+):/ && $1 ne 'lo';
    }
}
print $json->encode({ready => $version, netns => $netns, external_interfaces => $interfaces}), "\n";
while (my $line = <STDIN>) {
    my $batch = $json->decode($line);
    my $input = $header . join('', map { join("\t", split /\s+/, $_) . "\n" } @$batch);
    open my $input_fh, '<', \$input or die "cannot open VCF batch";
    my $parser = Bio::EnsEMBL::VEP::Parser->new({
        config => $runner->config, format => 'vcf', file => $input_fh,
        valid_chromosomes => $runner->valid_chromosomes,
    });
    $runner->get_InputBuffer->parser($parser);
    my @records;
    while (my $rec = $runner->next_output_line(1)) { push @records, $rec; }
    print $json->encode(\@records), "\n";
}
$runner->finish();
