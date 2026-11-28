!  ViaComplex_cl.f90 
!
!  FUNCTIONS:
!  ViaComplex_cl - Entry point of console application.
!
!*************************************************************************************
!
!  PROGRAM: ViaComplex_cl
!
!  PURPOSE:  Entry point for the console application.
!
!*************************************************************************************
program ViaComplex_cl
    use ViaComplexGlobals
    implicit none
    print *, ''    
    print *, '                             ViaComplex V.1.0'
    print *, ''
    print *, '           <Landscape Analysis of Genome Maintenance Gene Networks>'
    print *, ''
    print *, '                          Copyright (C) 2009  UFRGS'
    print *, ''
    print *, '                                 Contact:'
    print *, ''
    print *, '                     Mauro A. A. Castro (mauro@ufrgs.br)'
    print *, '            Unidade de Bioinformatica, Departamento de Bioquimica'
    print *, '                  Universidade Federal do Rio Grande do Sul'
    print *, ''
    print *, '                  Jose Rybarczyk (jose.rybarczyk@gmail.com)'   
    print *, '           Laboratorio de Estruturas Celulares, Instituto de Fisica'
    print *, '                  Universidade Federal do Rio Grande do Sul'
    print *, ''
    print *, '               Distributed under the GNU General Public License'
    print *, ''
    print *, '                Type "help" or "help <command>" for information'
    print *, '                    on the commands that are available.'
    print *, ''
    !Initial settings
    comm1='default'
    comm2='ini6734'
    call settings()
    call inifiles()
    !Initial options
    do while(input .ne.'exit')
        print *, ''
        write(*,0001)
        read(*,'(A510)',iostat=erro)input
        read(input,*,iostat=erro)input,comm1,comm2
        print *, ''
        select case (input)
            case ('about')
                call about()        
            case ('citations')
                call citations()
            case ('ls')
                call lista()
            case ('help')
                call help()
            case ('license')
                call license()
            case ('stat')
                if(trim(comm1).eq.'')then
                    print *, ' Expecting parameter'
                    else
                    call statsub()
                endif
            case ('land')
                select case(samp)
                    case('1')
                    sample=.false.
                    case('2')
                    sample=.true.
                    case default
                    sample=.false.
                end select
                if(trim(comm1).eq.'')then
                    print *, ' Expecting parameter'
                    else
                    call landsub()
                endif
            case ('landtop')
                if(trim(comm1).eq.'gmmodel')comm1=gmmodel
                if(trim(comm1).eq.'')then
                    print *, ' Expecting parameter'
                    else
                    call landtop()
                endif
             case ('set')
                call settings()
            case ('version')
                call version()
            case default
               If(trim(input) .ne. 'exit') Then
                  Write(*,*) ' Invalid option'
               Else
                  Continue
               Endif 
        end select
    comm1=''
    comm2=''
    end do
    0001 format('ViaComplex > ',$)
end program ViaComplex_cl

subroutine settings()
    use ViaComplexGlobals
    implicit none
    real numtest
    character*510 displ
    integer alen,band
    select case(comm1)
        case('nboot')
            if(trim(comm2).eq.'')then
                write(displ,'(I6)')nboot
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            read(comm2,*,iostat=erro)numtest
            if(erro.ne.0.)then
                print *, ' Ambiguous parameter "',trim(comm2),'"'
            else
                if(numtest.lt.1000.or.numtest.gt.100000)then
                    print *, ' Bootstrap number out of range"',trim(comm2),'"'
                    else
                    read(comm2,*,iostat=erro)nboot
                    if(erro.ne.0.)then
                        print *, ' Ambiguous parameter "',trim(comm2),'"'
                        else 
                        print *, ' Bootstrap number was updated to "',trim(comm2),'"'
                    endif
                endif
            endif
        case('fdrcut')
            if(trim(comm2).eq.'')then
                write(displ,'(F7.4)')fdrcut
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            read(comm2,*,iostat=erro)numtest
            if(erro.ne.0.)then
                print *, ' Ambiguous parameter "',trim(comm2),'"'
            else
                if(numtest.lt.0.or.numtest.gt.1)then
                    print *, ' FDR cuttof out of range"',trim(comm2),'"'
                    else
                    read(comm2,*,iostat=erro)fdrcut                  
                    if(erro.ne.0.)then
                        print *, ' Ambiguous parameter "',trim(comm2),'"'
                        else 
                        print *, ' FDR cuttof was updated to "',trim(comm2),'"'
                    endif
                endif 
            endif
        case('zoom')
            if(trim(comm2).eq.'')then
                write(displ,'(F5.1)')zoom
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            read(comm2,*,iostat=erro)numtest
            if(erro.ne.0.)then
                print *, ' Ambiguous parameter "',trim(comm2),'"'
            else
                if(numtest.lt.0.or.numtest.gt.100)then
                    print *, ' Zoom out of range"',trim(comm2),'"'
                    else
                    read(comm2,*,iostat=erro)zoom                  
                    if(erro.ne.0.)then
                        print *, ' Ambiguous parameter "',trim(comm2),'"'
                        else 
                        print *, ' Zoom was updated to "',trim(comm2),'"'
                    endif
                endif 
            endif  
        case('contrast')
            if(trim(comm2).eq.'')then
                write(displ,'(F5.1)')contrast
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            read(comm2,*,iostat=erro)numtest
            if(erro.ne.0.)then
                print *, ' Ambiguous parameter "',trim(comm2),'"'
            else
                if(numtest.lt.0.or.numtest.gt.100)then
                    print *, ' Contrast out of range"',trim(comm2),'"'
                    else
                    read(comm2,*,iostat=erro)contrast                  
                    if(erro.ne.0.)then
                        print *, ' Ambiguous parameter "',trim(comm2),'"'
                        else 
                        print *, ' Contrast was updated to "',trim(comm2),'"'
                    endif
                endif 
            endif              
        case('smoothness')
            if(trim(comm2).eq.'')then
                write(displ,'(F5.1)')smoothness
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            read(comm2,*,iostat=erro)numtest
            if(erro.ne.0.)then
                print *, ' Ambiguous parameter "',trim(comm2),'"'
            else
                if(numtest.lt.0.or.numtest.gt.100)then
                    print *, ' Smoothness out of range"',trim(comm2),'"'
                    else
                    read(comm2,*,iostat=erro)smoothness                  
                    if(erro.ne.0.)then
                        print *, ' Ambiguous parameter "',trim(comm2),'"'
                        else 
                        print *, ' Smoothness was updated to "',trim(comm2),'"'
                    endif
                endif 
            endif              
        case('resolution')
            if(trim(comm2).eq.'')then
                write(displ,'(F5.1)')resolution
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            read(comm2,*,iostat=erro)numtest
            if(erro.ne.0.)then
                print *, ' Ambiguous parameter "',trim(comm2),'"'
            else
                if(numtest.lt.0.or.numtest.gt.100)then
                    print *, ' Resolution out of range"',trim(comm2),'"'
                    else
                    read(comm2,*,iostat=erro)resolution                  
                    if(erro.ne.0.)then
                        print *, ' Ambiguous parameter "',trim(comm2),'"'
                        else 
                        print *, ' Resolution was updated to "',trim(comm2),'"'
                    endif
                endif 
            endif              
        case('clockw')
            if(trim(comm2).eq.'')then
                write(displ,*)clockw
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
                if(trim(comm2).ne.'null'.and.trim(comm2).ne.'90'.and.trim(comm2).ne.'180'.and.trim(comm2).ne.'270')then
                    print *, ' Ambiguous parameter "',trim(comm2),'"'
                else
                    clockw=trim(comm2)
                    print *, ' Clockwise orientation was updated to "',trim(comm2),'"'
                endif 
        case('samp')
            if(trim(comm2).eq.'')then
                write(displ,*)samp
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
                if(trim(comm2).ne.'1'.and.trim(comm2).ne.'2')then
                    print *, ' Ambiguous parameter "',trim(comm2),'"'
                else
                    samp=trim(comm2)
                    print *, ' Landscape analysis was updated to process "',trim(comm2),'" network states'
                endif  
        case('type3d')
            if(trim(comm2).eq.'')then
                write(displ,*)type3d
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
                if(trim(comm2).ne.'3d_graph'.and.trim(comm2).ne.'3d_surface')then
                    print *, ' Ambiguous parameter "',trim(comm2),'"'
                else
                    type3d=trim(comm2)
                    print *, ' Landscape analysis was updated to "',trim(comm2),'" graphic type'
                endif 
        case('statfile')
            if(trim(comm2).eq.'')then
                write(displ,*)statfile
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            statfile=trim(comm2)
            print *, ' GFAG output file was updated to "',trim(comm2),'"'
        case('landfile')
            if(trim(comm2).eq.'')then
                write(displ,*)landfile
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            landfile=trim(comm2)
            print *, ' GFAG output file was updated to "',trim(comm2),'"'    
        case('xname')
            if(trim(comm2).eq.'')then
                write(displ,*)xname
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            xname=trim(comm2)
            print *, ' X-axis name was updated to "',trim(comm2),'"'
        case('yname')
            if(trim(comm2).eq.'')then
                write(displ,*)yname
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            yname=trim(comm2)
            print *, ' Y-axis name was updated to "',trim(comm2),'"'
        case('zname')
            if(trim(comm2).eq.'')then
                write(displ,*)zname
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            zname=trim(comm2)
            print *, ' Z-axis name was updated to "',trim(comm2),'"'
        case('idmode')
            if(trim(comm2).eq.'')then
                write(displ,*)idmode
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            band=0
            select case (trim(comm2))
                case('symbol')
                    idmode=trim(comm2)
                case('unigene')
                    idmode=trim(comm2)
                case('uniprot')
                    idmode=trim(comm2)
                case('refseq')
                    idmode=trim(comm2)
                case('entrez')
                    idmode=trim(comm2)
                case('emblpeptide')
                    idmode=trim(comm2)
                case('emblgene')
                    idmode=trim(comm2)
            case default
            band=1
            print *, ' Ambiguous command "',trim(comm2),'"'
            end select
            if(band.eq.0)then
            print *, ' ViaCommplex was updated to use "',trim(comm2),'" format'
            print *, ' for standard procedures (i.e. GMM model)'
            endif
        case('build')
            if(trim(comm2).eq.'')then
                write(displ,*)build
                alen=len(trim(displ))
                write(*,0002) 'Current setting <',displ,' >.',' Change to: '
                read(*,*)comm2
            endif
            band=0
            select case (trim(comm2))
                case('edgenode')
                    build=trim(comm2)
                case('edge')
                    build=trim(comm2)
                case('node')
                    build=trim(comm2)
                case default
                    band=1
                    print *, ' Ambiguous command "',trim(comm2),'"'
            end select
            if(band.eq.0)then
            print *, ' ViaCommplex was updated to use "',trim(comm2),'" format'
            print *, ' for landscape analysis.'
            endif                        
        case('')
            print *, ' Expecting parameter'
        case('default')
            build='edgenode'
            clockw='null'        
            contrast=50
            fdrcut=0.05     
            idmode='symbol'
            landfile='plot.pdf'
            nboot=5000  
            resolution=25
            samp='1'            
            smoothness=50                     
            statfile='stat.csv'
            type3d='3d_graph'
            xname='X-axis'
            yname='Y-axis'
            zname='Z-axis'
            zoom=50            
            !Outras opções a implementar
            !legen=''
            plotexp=.true.
            gmmodel='netmod.ini'
            if(trim(comm2).ne.'ini6734')then
                print *, ' All parameters were updated to "',trim(comm1),'"'
            endif  
        case default
            print *, ' Ambiguous command "',trim(comm1),'"'     
    end select
    comm1=''
    comm2=''
    0002 format(A19,A<alen>,A3,A12,$)
end subroutine settings

subroutine about()
    use ViaComplexGlobals
    implicit none
    print *, ' -------------------------------------------------------------------------'
    print *, ' About'
    print *, ''
    print *, ' Welcome to the ViaComplex V.1.0'
    print *, ' ViaComplex lets you analyze gene expression datasets in the context of'
    print *, ' gene networks associated to genome maintenance mechanisms. It is released'
    print *, ' under an open source license and is completely free for any use. The'
    print *, ' motivation for this software comes from two previous publications:'
    print *, ''
    print *, ' 1) Castro MAA, Mombach JCM, de Almeida RMC, Moreira JCF. Impaired'
    print *, '    expression of NER gene network in sporadic solid tumors.'
    print *, '    Nucleic Acids Res., 35(6):1859-67, 2007. PMID:17332015'
    print *, ''
    print *, ' 2) Castro MAA, Dalmolin, RLS, Moreira JCF, Mombach JCM, de Almeida RMC.'
    print *, '    Evolutionary origins of human apoptosis and genome-stability gene'
    print *, '    networks. Nucleic Acids Res., 36(19):6269-83, 2008. PMID:18832373'
    print *, ''
    print *, ' The first paper presents the network-based model of apoptosis and genome' 
    print *, ' stability pathways and defines a set of genes that characterizes each'
    print *, ' genetic system. The second paper analyses the model and transfers'
    print *, ' functional information from several experiments to the network topology.' 
    print *, ' In order to systematize the methods developed in these papers, here'
    print *, ' ViaComplex provides tools that may help potential users to test different' 
    print *, ' high-throughput experiments in the perspective of six core genome'
    print *, ' maintenance mechanisms: apoptosis, chromosome stability, nucleotide' 
    print *, ' excision repair (NER), base excision repair (BER), mismatch repair (MMR)' 
    print *, ' and recombinational repair (RER) - homologous recombinational repair (HRR)' 
    print *, ' and non-homologous end joining (NHEJ).'
    print *, ''
    print *, ' Contact:'
    print *, ''
    print *, ' Mauro Castro (mauro@ufrgs.br)'
    print *, ' Departamento de Bioquimica, Lab32'
    print *, ' Universidade Federal do Rio Grande do Sul,'
    print *, ' Rua Ramiro Barcelos 2600-anexo,'
    print *, ' Porto Alegre 90035-003, Brazil.'
    print *, ''
    print *, ' Jose Rybarczyk (jose.rybarczyk@gmail.com)'
    print *, ' Instituto de Fisica, LabCel'
    print *, ' Universidade Federal do Rio Grande do Sul,'
    print *, ' Av. Bento Goncalves 9500, PO Box 15051,'
    print *, ' Porto Alegre 91501-970, Brazil.'
    print *, ''
    print *, ' -------------------------------------------------------------------------'
end subroutine about

subroutine citations()
    use ViaComplexGlobals
    implicit none
    print *, ' -------------------------------------------------------------------------'
    print *, ' Citations'
    print *, ''        
    print *, '    Castro MAA, Mombach JCM, de Almeida RMC, Moreira JCF. Impaired'
    print *, '    expression of NER gene network in sporadic solid tumors.'
    print *, '    Nucleic Acids Res., 35(6):1859-67, 2007. PMID:17332015'
    print *, ''
    print *, '    Castro MAA, Dalmolin, RLS, Moreira JCF, Mombach JCM, de Almeida RMC.'
    print *, '    Evolutionary origins of human apoptosis and genome-stability gene'
    print *, '    networks. Nucleic Acids Res., 36(19):6269-83, 2008. PMID:18832373'
    print *, ''  
    print *, '    Castro, MAA, Onsten, TG, de Almeida, RMC, Moreira, JCF. Profiling'
    print *, '    cytogenetic diversity with entropy-based karyotypic analysis. Journal'
    print *, '    of Theoretical Biology 234:487-495, 2005.'
    print *, ''
    print *, '    Castro, MAA, Onsten, TG, Moreira, JCF. de Almeida, RMC. Chromosome' 
    print *, '    aberrations in solid tumors have a stochastic nature. Mutation'  
    print *, '    Research 600:150-164, 2006.'
    print *, ''
    print *, '    Batagelj V, Mrvar A, Pajek. Analysis and Visualization of Large'  
    print *, '    Networks. In Jünger, M., Mutzel, P., (Eds.) Graph Drawing Software.' 
    print *, '    Springer, Berlin 2003. p. 77-103.'
    print *, ''
    print *, '    Benjamini, Y, Hochberg, Y. Controlling the False Discovery Rate - A' 
    print *, '    Practical and Powerful Approach to Multiple Testing. Journal of the' 
    print *, '    Royal Statistical Society Series B-Methodological 57:289-300, 1995.'
    print *, ''
    print *, '    Hooper SD, Bork P. Medusa: a simple tool for interaction graph' 
    print *, '    analysis. Bioinformatics, 21(24):4432-3, 2005.'
    print *, ''
    print *, '    Ravasz E, Somera AL, Mongru DA, Oltvai ZN, Barabasi AL. Hierarchical' 
    print *, '    organization of modularity in metabolic networks.  Science, 297'
    print *, '    (5586):1551-5, 2002.'
    print *, ''    
    print *, ' -------------------------------------------------------------------------'
end subroutine citations


subroutine license()
    use ViaComplexGlobals
    implicit none
    print *, ' -------------------------------------------------------------------------'
    print *, ' License'  
    print *, '' 
    print *, '                              ViaComplex V.1.0'
    print *, ''
    print *, '           <Landscape Analysis of Genome Maintenance Gene Networks>'
    print *, ''
    print *, '                          Copyright (C) 2009  UFRGS' 
    print *, ''
    print *, ''
    print *, ' This program is free software: you can redistribute it and/or '
    print *, ' modify it under the terms of the GNU General Public License as '
    print *, ' published by the Free Software Foundation, either version 3 of the '
    print *, ' License, or (at your option) any later version.'
    print *, ''
    print *, ' This program is distributed in the hope that it will be useful, '
    print *, ' but WITHOUT ANY WARRANTY; without even the implied warranty of '
    print *, ' MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the'
    print *, ' GNU General Public License for more details.'
    print *, ''
    print *, ' You should have received a copy of the GNU General Public License '
    print *, ' along with this program. If not, see <http://www.gnu.org/licenses/>'
    print *, ''
    print *, ' *** NOTE ***'
    print *, ' This license applies to all other files that do not explicitly specify' 
    print *, ' another license.'
    print *, ' *** END NOTE ***'
    print *, '' 
    print *, ' Contact:'
    print *, ''
    print *, ' Mauro Castro (mauro@ufrgs.br)'
    print *, ' Departamento de Bioquimica, Lab32'
    print *, ' Universidade Federal do Rio Grande do Sul,'
    print *, ' Rua Ramiro Barcelos 2600-anexo,'
    print *, ' Porto Alegre 90035-003, Brazil.'
    print *, ' -------------------------------------------------------------------------'
end subroutine license


subroutine version()
    use ViaComplexGlobals
    implicit none
    print *, ' -------------------------------------------------------------------------'
    print *, ' Version'
    print *, ''
    print *, ' ViaComplex v1.0'
    print *, ' -------------------------------------------------------------------------'
end subroutine version

subroutine help()
    use ViaComplexGlobals
    implicit none
    select case(comm1)
    case('help')
        print *, ' -------------------------------------------------------------------------'
        print *, ' Help'
        print *, ''
        print *, ' This command provides useful information on the use of this program. The'
        print *, ' correct usage is'
        print *, ''
        print *, '     help'
        print *, ''
        print *, ' which gives a list of all available commands with a brief description of'
        print *, ' each or'
        print *, ''
        print *, '     help <command> '
        print *, ''
        print *, ' which gives detailed information on the use of <command>.'
        print *, ''
        print *, ' -------------------------------------------------------------------------'
    case('citations')
        print *, ' -------------------------------------------------------------------------'
        print *, ' Citations'
        print *, ''
        print *, ' This command shows a list of publications that have motivated the'
        print *, ' construction of this software and that you may consider using when'
        print *, ' publishing the results of a ViaComplex analysis'
        print *, ''
        print *, ' -------------------------------------------------------------------------'                        
    case('about')
        print *, ' -------------------------------------------------------------------------'
        print *, ' About'
        print *, ''
        print *, ' This command provides some general information about the program'
        print *, ' -------------------------------------------------------------------------'
    case('ls') 
        print *, ' -------------------------------------------------------------------------'
        print *, ' Ls'
        print *, ''
        print *, ' This command lists all files in current directory'
        print *, ''
        print *, ' For example,'
        print *, ''
        print *, '     ls'
        print *, ''
        print *, ''
        print *, '     [.]                     gfag_entrez.ini         '
        print *, '     [..]                    gfag_refseq.ini         '
        print *, '     codes.ini               gfag_symbol.ini         '
        print *, '     [Debug]                 gfag_unigene.ini        '
        print *, '     disifl.lib              gfag_uniprot.ini        '
        print *, '     disifm.lib              landdata.f90            '
        print *, '     dislin.f90              landdata_top.f90        '
        print *, '     expression_a.dat        landplot.f90            '
        print *, '     expression_a_b.dat      landsub.f90             '
        print *, '     gfags.dat               landtop.f90             '
        print *, '     gfag_emblgene.ini       license.txt             '
        print *, '     gfag_emblpep.ini        lista.F90'
        print *, ' -------------------------------------------------------------------------'
    
    case('stat')
        print *, ' -------------------------------------------------------------------------'
        print *, ' Stat'
        print *, ''
        print *, ' The "stat" command is used to estimate the relative expression level of'
        print *, ' Groups of Functionally Associated Genes (GFAGs). Here ViaComplex deal'
        print *, ' with lists of genes, which must be added to the software together with'
        print *, ' microarray data from two samples ( experiment  vs.  control ). This'
        print *, ' function is designed to the analysis of high-throughput microarray data'
        print *, ' and to compare two matched pairs of expression libraries. The format of'
        print *, ' the data input and the statistical method are described in the PDF'
        print *, ' file "Help.pdf", which is included in the download package. The "Stat"'
        print *, ' command analyses a file called <file name>. The correct usage is'
        print *, ''
        print *, '     stat  <file name>'
        print *, ''
        print *, ' For example,'
        print *, ''
        print *, '     stat  expression_a_b.dat'
        print *, ''
        print *, ' would execute the file named "expression_a_b.dat". This file must be in'
        print *, ' the same directory as the executable. With this option the expression'
        print *, ' data will be analysed considering the GFAGs described for the Genome'
        print *, ' Maintenance Mechanism model. In order to use different GFAGs a second'
        print *, ' file must be added to the command line as'
        print *, ''
        print *, '     stat  <file name>  <file name>'
        print *, ''
        print *, ' For example,'
        print *, ''
        print *, '     stat  expression_a_b.dat  gfags.dat'
        print *, ''   
        print *, ' These file samples are included in the download package; please, use'  
        print *, ' them as reference to prepare your data input or see "Help.pdf" file'
        print *, ' for further descriptions.'
        print *, '' 
        print *, ' Example of data format for two-microarray input:'
        print *, ' -------------------------------------------------------'
        print *, ' Probe        ID_Type     Signal_Exper.   Signal_Contr. '
        print *, ' -------------------------------------------------------'
        print *, ' 1007_s_at    DDR1        96.60           770.3'
        print *, ' 1053_at      RFC2        87.50           35.6'
        print *, ' 117_at       HSPA6       5.40            38.9'
        print *, ' 121_at       PAX8        161.30          441'
        print *, ' 1255_g_at    GUCA1A      7.60            17.3'
        print *, ' Etc.     '
        print *, ' -------------------------------------------------------'
        print *, ' IMPORTANT:'        
        print *, ' Avoid using slash (/), comma (,) or blanks ( ).'
        print *, ''
        print *, ''
        print *, ' Settings that act on "stat" command:'
        print *, ''
        print *, ' Several parameters can be changed before running the analysis.'        
        print *, ' These parameters are indicated below. For the correct usage,' 
        print *, ' please see the "set" command instructions.'
        print *, ' --------------------------------------------------------'
        print *, ' Parameter        Options                 Default Setting'
        print *, ' --------------------------------------------------------'
        print *, ' fdrcut           <0. to 1.>                        0.05'
        print *, ' idmode           <symbol>                        symbol'
        print *, '                  <entrez>'
        print *, '                  <refseq>'
        print *, '                  <uniprot>'
        print *, '                  <unigene>'
        print *, '                  <emblgene>'
        print *, '                  <emblpeptide>'
        print *, ' nboot            <1000 to 100000>                  5000'
        print *, ' statfile         <name.csv>                    stat.csv'
        print *, '                  <name.dat>'
        print *, ' --------------------------------------------------------'
        print *, ''         
        print *, ' -------------------------------------------------------------------------'
    case('set')
        print *, ' -------------------------------------------------------------------------'
        print *, ' Set'
        print *, ''
        print *, ' This command is used to set some general features of the model or program'
        print *, ' behavior. The correct usage is'
        print *, ''        
        print *, '     set <parameter> <new setting>'
        print *, ''        
        print *, ' Parameters:'        
        print *, ''        
        print *, ' Build        -- Defines the constrution mode of the landscape data.' 
        print *, ' Clockw       -- Sets the graph orientation in the landscape.'
        print *, ' Contrast     -- Sets the contrast of the landscape graphics.'
        print *, ' Default      -- Sets all parameters to default settings (see below)'
        print *, ' Fdrcut       -- Sets the FDR cuttof in the statiscical analysis.' 
        print *, ' Idmode       -- Sets gene/protein IDs used in all analysis.'
        print *, ' Landfile     -- The name of the file to save the landscape analysis.' 
        print *, ' Nboot        -- The number of bootstraps in the statiscical analysis.' 
        print *, ' Type3d       -- The graphic layout type of the landscape analysis.'
        print *, ' Resolution   -- Sets the resolution of the landscape graphics.'
        print *, ' Samp         -- Sets the landscape analysis to one or two samples.'
        print *, ' Smoothness   -- Sets the smoothness of the landscape graphics.' 
        print *, ' Statfile     -- The name of the file to save the statiscical analysis.'
        print *, ' Xnane        -- The name of the X-axis in the landscape graph.'
        print *, ' Ynane        -- The name of the Y-axis in the landscape graph.'
        print *, ' Znane        -- The name of the Z-axis in the landscape graph.'
        print *, ' Zoom         -- Sets the dimension of the image plotted in file.'
        print *, '' 
        print *, '' 
        print *, ' Default settings:' 
        print *, ''
        print *, ' --------------------------------------------------------'
        print *, ' Parameter        Options                 Default Setting'
        print *, ' --------------------------------------------------------'
        print *, ' build            <edgenode>                    edgenode'
        print *, '                  <edge>'
        print *, '                  <node>'
        print *, ' clockw           <null>                            null'
        print *, '                  <90>'
        print *, '                  <180>'
        print *, '                  <270>'
        print *, ' contrast         <0 to 100>                          50'
        print *, ' default           non                                --'
        print *, ' fdrcut           <0. to 1.>                        0.05'
        print *, ' idmode           <symbol>                        symbol'
        print *, '                  <entrez>'
        print *, '                  <refseq>'
        print *, '                  <uniprot>'
        print *, '                  <unigene>'
        print *, '                  <emblgene>'
        print *, '                  <emblpeptide>'
        print *, ' landfile         <name.pdf>                    plot.pdf'
        print *, '                  <name.eps>' 
        print *, '                  <name.ps>' 
        print *, ' nboot            <1000 to 100000>                  5000'
        print *, ' type3d           <3d_graph>                    3d_graph'
        print *, '                  <3d_surface>'
        print *, ' resolution       <0 to 100>                          25'
        print *, ' samp             <1 or 2>                             1'
        print *, ' smoothness       <0 to 100>                          50'
        print *, ' statfile         <name.csv>                    stat.csv'
        print *, '                  <name.dat>'
        print *, ' xname            <name>                          X-axis'
        print *, ' yname            <name>                          Y-axis'
        print *, ' zname            <name>                          Z-axis'
        print *, ' zoom             <0 to 100>                          50'
        print *, ' --------------------------------------------------------'
        print *, ''
        print *, ' -------------------------------------------------------------------------'
    case('land')
        print *, ' -------------------------------------------------------------------------'
        print *, ' Land'
        print *, ''
        print *, ' ViaComplex uses a network-base model of Genome Maintenance Mechanisms'
        print *, ' (GMM) comprising 180 genes that participate in human apoptosis and'
        print *, ' genome-stability functions, as previously described at Castro et al.'
        print *, ' (Nucleic Acids Res. 2007;35(6):1859-67). This model is ilustrated in'
        print *, ' the "Help.pdf" file. The "land" command is used to run the landscape'
        print *, ' analysis of the GMM model. The correct usage is'
        print *, ''        
        print *, '     land <file name>'
        print *, ''        
        print *, ' The "land" command can read discrete or continuous data. Both types of'
        print *, ' date are distributed onto the network graph according to the options'
        print *, ' available in the "set" comand (e.g. contrast, resolution, smoothness'
        print *, ' and zoom). Data input must be in .txt or .dat files, in tab- or'
        print *, ' comma-separated format. Data should be organized as follows:'
        print *, '' 
        print *, ' This example considers just one array: '
        print *, ' ------------------------------------'
        print *, ' Probe        ID_Type         Signal '
        print *, ' ------------------------------------'
        print *, ' 1007_s_at    DDR1            96.60 '
        print *, ' 1053_at      RFC2            87.50 '
        print *, ' 117_at       HSPA6           5.40 '
        print *, ' 121_at       PAX8            161.30 '
        print *, ' 1255_g_at    GUCA1A          7.60 '
        print *, ' Etc.     '
        print *, ' ------------------------------------'
        print *, ' (e.g. "expression_a.dat" file)'
        print *, ''
        print *, ' For example,'
        print *, ''
        print *, '     land  expression_a.dat'
        print *, ''   
        print *, ' This file sample is included in the download package; please, use'  
        print *, ' them as reference to prepare your data input or see "Help.pdf" file'
        print *, ' for further descriptions. In order to compare two network states,'
        print *, ' first you must set the "samp" parameter to "2". For example,'
        print *, ''
        print *, '     set  samp'
        print *, ''
        print *, '          Current setting <1>. Change to: 2'
        print *, ''
        print *, ' With this setting the "land" command will read another collum in the' 
        print *, ' data input. Therefore, the data input should be organized as'
        print *, ''
        print *, ' -------------------------------------------------------'
        print *, ' Probe        ID_Type     Signal_Exper.   Signal_Contr. '
        print *, ' -------------------------------------------------------'
        print *, ' 1007_s_at    DDR1        96.60           770.3'
        print *, ' 1053_at      RFC2        87.50           35.6'
        print *, ' 117_at       HSPA6       5.40            38.9'
        print *, ' 121_at       PAX8        161.30          441'
        print *, ' 1255_g_at    GUCA1A      7.60            17.3'
        print *, ' Etc.     '
        print *, ' -------------------------------------------------------'
        print *, ' The "expression_a_b.dat" file sample is included in the'
        print *, ' download package.'
        print *, ''
        print *, ' IMPORTANT:'        
        print *, ' Avoid using slash (/), comma (,) or blanks ( ) in the input files.'
        print *, ''
        print *, ''
        print *, ' Further Settings:'
        print *, ''
        print *, ' Several parameters can be changed before running the analysis.'        
        print *, ' These parameters are indicated below. For the correct usage,' 
        print *, ' please see the "set" command instructions.'
        print *, '' 
        print *, ' Parameters that act on "land" command:'
        print *, ' --------------------------------------------------------'
        print *, ' Parameter        Options                 Default Setting'
        print *, ' --------------------------------------------------------'
        print *, ' build            <edgenode>                    edgenode'
        print *, '                  <edge>'
        print *, '                  <node>'
        print *, ' clockw           <null>                            null'
        print *, '                  <90>'
        print *, '                  <180>'
        print *, '                  <270>'
        print *, ' contrast         <0 to 100>                          50'
        print *, ' idmode           <symbol>                        symbol'
        print *, '                  <entrez>'
        print *, '                  <refseq>'
        print *, '                  <uniprot>'
        print *, '                  <unigene>'
        print *, '                  <emblgene>'
        print *, '                  <emblpeptide>'
        print *, ' landfile         <name.pdf>                    plot.pdf'
        print *, '                  <name.eps>' 
        print *, '                  <name.ps>' 
        print *, ' type3d           <3d_graph>                    3d_graph'
        print *, '                  <3d_surface>'
        print *, ' resolution       <0 to 100>                          25'
        print *, ' samp             <1 or 2>                             1'
        print *, ' smoothness       <0 to 100>                          50'
        print *, ' xname            <name>                          X-axis'
        print *, ' yname            <name>                          Y-axis'
        print *, ' zname            <name>                          Z-axis'
        print *, ' zoom             <0 to 100>                          50'
        print *, ' --------------------------------------------------------'
        print *, ''  
        print *, ' -------------------------------------------------------------------------'
    case('landtop')
        print *, ' -------------------------------------------------------------------------'
        print *, ' Landtop'
        print *, ''
        print *, ' This command deal with Topological Overlap Analysis (TOA).'
        print *, ' The correct usage is'
        print *, ''        
        print *, '     landtop <file name>'
        print *, ''   
        print *, ' TOA calculates the degree of functional overlap among all nodes of a'
        print *, ' network according to Ravasz et al. (Science, 2002, 297(5586):1551-5).'
        print *, ' The "landtop" plots this information onto the network graph using the'
        print *, ' same algorithm from "land" command. Therefore, you can input your network'
        print *, ' model and inspect the landscape produced by TOA. The resulting TO value'
        print *, ' between each node pair is plotted in the equidistant point of the graph,' 
        print *, ' as exemplified in the "Help.pdf" file (the command "landtop gmmodel"'
        print *, ' will plot this example).'        
        print *, ''  
        print *, ' The "landtop" command can read two types of network formats: Pajek or'
        print *, ' Medusa. Two examples are available at the download package:'
        print *, ' "stab_network.dat" and "stab_network.net".'
        print *, ''  
        print *, ' -------------------------------------------------------------------------'
    case('version')
        print *, ' -------------------------------------------------------------------------'
        print *, ' Version'
        print *, ''
        print *, ' This command shows the release version of the program.'
        print *, ' -------------------------------------------------------------------------'
    case('')
        print *, ' -------------------------------------------------------------------------'
        print *, ' Commands that are available from the command line:'
        print *, ''
        print *, ' about           -- Describes the program'
        print *, ' citations       -- Appropriate citation of program'
        print *, ' help            -- Provides detailed description of commands'
        print *, ' land            -- Builds landscape graphics of functional data'
        print *, ' landtop         -- Builds landscape graphics of topological overlap'
        print *, ' license         -- GNU General Public License'
        print *, ' ls              -- Lists all files in current directory'
        print *, ' set             -- Sets run conditions'
        print *, ' stat            -- Estimates the relative gene expression level of GFAGs'
        print *, ' version         -- Shows program version'
        print *, ''
        print *, ' -------------------------------------------------------------------------'
    case default
    print *, 'Could not find command "',trim(comm1),'"'
    end select
end subroutine help


subroutine inifiles()
    use ViaComplexGlobals
    implicit none
    logical ext1,ext2,ext3,ext4,ext5,ext6,ext7,ext8,ext9
    
    inquire (file='codes.ini', exist=ext1)
    inquire (file='netmod.ini', exist=ext2)
    inquire (file='gfag_emblgene.ini', exist=ext3)
    inquire (file='gfag_emblpep.ini', exist=ext4)
    inquire (file='gfag_entrez.ini', exist=ext5)
    inquire (file='gfag_refseq.ini', exist=ext6)
    inquire (file='gfag_symbol.ini', exist=ext7)
    inquire (file='gfag_unigene.ini', exist=ext8)
    inquire (file='gfag_uniprot.ini', exist=ext9)
	
	if(ext1 .eq. .false. .or. ext2 .eq. .false. .or. ext3 .eq. .false. .or. ext4 .eq. .false. &
	 .or. ext5 .eq. .false. .or. ext6 .eq. .false. .or. ext7 .eq. .false. .or. ext8 .eq. .false. &
	 .or. ext9 .eq. .false.)then
        print *, '-------------------------------------------------------------------------'
        print *, 'Warning!'
        print *, 'One or more files necessary to initiate the application are'
        print *, 'absent. These files must be in the same directory of the'
        print *, 'executable in order to use all ViaComplex functions.'
	    print *, ''	
	    print *, ' Absent file(s):'
	    print *, ''
	    if(ext1.eq..false.)print *,'     codes.ini'
	    if(ext2.eq..false.)print *,'     netmod.ini'
	    if(ext3.eq..false.)print *,'     gfag_emblgene.ini'
	    if(ext4.eq..false.)print *,'     gfag_emblpep.ini'
	    if(ext5.eq..false.)print *,'     gfag_entrez.ini'
	    if(ext6.eq..false.)print *,'     gfag_refseq.ini'
	    if(ext7.eq..false.)print *,'     gfag_symbol.ini'
	    if(ext8.eq..false.)print *,'     gfag_unigene.ini'
	    if(ext9.eq..false.)print *,'     gfag_uniprot.ini'
	    print *, '-------------------------------------------------------------------------'	    
	    print *, ''
	    write(*,0003) 	    
	    0003 format ('  Exit the software (y/n)?',$)
	    read(*,*)input
	    if(input.eq.'y'.or.input.eq.'Y')then
	        input='exit'
	        else
	        input=''
	    endif
	endif
	
end subroutine inifiles