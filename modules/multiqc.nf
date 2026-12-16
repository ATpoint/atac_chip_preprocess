process Multiqc {

    label 'process_multiqc'

    input:
    path(everything)

    output:
    path("*multiqc_report.html"), emit: report
    path("*_data"), emit: data
    eval("multiqc --version | sed 's/.*version //'"), emit: version

    script:
    """
    multiqc .
    """

}
