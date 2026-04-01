#!/usr/bin/perl

use strict;
use warnings;
use utf8;

my ($file) = @ARGV;
my @dotos = readDotosAndEchoFile($file);
writeDotos(\@dotos);


sub readDotosAndEchoFile
{
	my $file = shift;
	defined($file) or die "USAGE: $0 filename\n";
	open(my $fh, "<", $file) or die "$0: Cannot open $file : $!\n";
	my $flag = 0;
	while (<$fh>) {
		chomp;
		my $line = $_;
		if (/^# begin dotos/) {
			$flag = 1;
			next;
		}

		if (/^# end dotos/) {
			$flag = 0;
			next;
		}

		if ($flag) {
			my $doto = cleanName($line);
			push @dotos, $doto if ($doto =~ /\.o$/);
		}

		print "$line\n";
	}

	close($fh);
	print STDERR "$0: Found ".scalar(@dotos)." dotos in $file\n";
	return @dotos;
}

sub cleanName
{
	my ($txt) = @_;
	$txt =~ s/[ \t]//g;
	$txt =~ s/\\//;
	return $txt;
}

sub writeDotos
{
	my ($dotos) = @_;
	print "\n";
	foreach my $doto (@$dotos) {
		writeDoto($doto);
	}
}

sub writeDoto
{
	my ($doto) = @_;
	my $src = $doto;
	$src =~ s/\.o$/.cpp/;
	if (!(-r "$src")) {
		$src =~ s/\.cpp$/.c/;
	}

	my $other_deps = "";
	print "$doto: $src $other_deps\n";
	print "\t\$(CC) -o $doto -c $src -I \$(INCLUDES) \$(CPPFLAGS)\n\n";
}

