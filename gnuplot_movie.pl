#!/usr/bin/perl
use Getopt::Std;
use FindBin;
use lib "$FindBin::Bin/../utils-gp/perl";
use GpMovie;
getopts("hj:ln:p:tuw");
$gpm="../utils-gp/bin/gpm_process";
$gpc="../utils-gp/bin/make_contour";
$gpp="../utils-gp/bin/gpp_info";

# Print help information if requested
if ($opt_h) {
    print "Usage: ./gnuplot_movie.pl {<options>} <filename> <suffix> {<z_min> <z_max>}\n";
    print "\nOptions:\n";
    print "-h           (Print this information)\n";
    print "-j <n>       (Render every n frames)\n";
    print "-l           (Clean the grid up before rendering)\n";
    print "-p <n>       (Render output in parallel using n procs)\n";
    print "-n <n>       (Render up to this number of files)\n";
    print "-t           (Add tracers)\n";
    print "-u           (Add undeformed fields)\n";
    print "-w           (Render PNGs only without making a movie)\n";
    exit 0;
}

die "Need either two or four arguments" unless $#ARGV==1 || $#ARGV==3;

# Make output directory
$e=$ARGV[0];
($ebase,$odir)=GpMovie::frames_dir($e);

# Set color range
if($#ARGV==3) {
    $cb="[@ARGV[2]:@ARGV[3]]";
} else {
    $cb="[*:*]";
}

# Choose palette based on the field type
%pals=qw(w psy   p pag   rho byp   ds gab   dp gab   J lil   div lil);
$pal=defined $pals{$ARGV[1]}?$pals{$ARGV[1]}:"paw";
$set_pal=`$gpp gnu $pal`;

# Open header file if available. It has a line "<start time> <end time>
# <frames>" for each run of the simulation, including any restarts.
if(-e "${e}/header") {
    open A,"${e}/header" or die "Error reading header\n";
    $f0=0;
    while(<A>) {
        @seg=split;
        push @segs,[$f0,@seg];
        $f0+=$seg[2];
    }
    close A;
    $header=1;
}

# Set gnuplot header based on the filename. Strip out any directories from the filename.
my $ridx=rindex($ebase,'/')+1;
if($ridx) {
    $sim_type=substr($ebase, rindex($ebase,'/')+1);
    $sim_type=~s/\d//g;
} else {
    $sim_type=$ebase;
}
$sim_type="piston" if $sim_type=~/^piston_G/;
$sim_type="flag" if $sim_type=~/^f._/;
$sim_type="sediment" if $sim_type=~/^sed.*_/;
$gh="gp_headers/$sim_type.gnuplot";
$gh="gp_headers/default.gnuplot" unless -e $gh;

# Check for case of no phi field
$no_phi=1 unless -e "${e}/phi.0";

# Read the Gnuplot header, keeping the tagged lines for the options in use,
# and make the substitutions that are the same for every frame
$gp=GpMovie::read_header($gh,HEA=>$header,TRA=>$opt_t,UND=>$opt_u);
$gp=join "",grep {!($no_phi && /LEVELSET/)} split /^/,$gp;
$gp=~s/SET_PALETTE/$set_pal/;
$gp=~s/CBRANGE/$cb/;

# Returns the simulation time of frame $a, using the header segment that
# contains it
sub frame_time {
    my $a=shift;
    my $s=$segs[0];
    for(@segs) {$s=$_ if $a>=$$_[0];}
    return $$s[1]+($$s[2]-$$s[1])*($a-$$s[0])/$$s[3];
}

# Returns the files that frame $a reads, the field file first
sub frame_files {
    my $a=shift;
    my @f=("$e/$ARGV[1].$a");
    push @f,"$e/phi.$a" unless $no_phi;
    push @f,"$e/X.$a","$e/Y.$a" if $opt_u;
    push @f,"$e/trace.$a" if $opt_t;
    return @f;
}

# Returns the Gnuplot commands for frame $a
sub frame_script {
    my $a=shift;

    # Prepare output and tracer filenames
    my $of=sprintf "%s/fr_%04d",$odir,$a;
    my $tfile="$e\/trace.$a";

    # Clean up field if requested
    my $lset="<$gpc $e/phi.$a - 0";
    my $infile=$opt_l?"<$gpm -c $e/phi.$a $e/$ARGV[1].$a -":"$e/$ARGV[1].$a";

    # Call the utility to clean up the undeformed fields if they are in use
    my ($xfield,$yfield);
    if($opt_u) {
        my $cmd=$no_phi?"$gpc":"$gpc -p $e/phi.$a";
        $xfield="<$cmd $e/X.$a - r -5 0.05 201";
        $yfield="<$cmd $e/Y.$a - r -5 0.05 201";
    }

    # Make the substitutions for this frame
    local $_=$gp;
    s/TRACERS/$tfile/ if $opt_t;
    if($header) {
        my $tif=sprintf "%.2f",frame_time($a);
        s/TIME/$tif/;
    }
    if($opt_u) {
        s/XFIELD/$xfield/;
        s/YFIELD/$yfield/;
    }
    s/INFILE/$infile/;
    s/LEVELSET/$lset/;
    s/OUTFILE/$of/;
    return $_;
}

# Render the frames in parallel
GpMovie::render(files=>\&frame_files,gnuplot=>\&frame_script,workers=>$opt_p,
                step=>$opt_j,last=>$opt_n);

# Additional code to automatically make a movie
GpMovie::make_movie($odir,"${ebase}_$ARGV[1].mov") unless $opt_w;
