{
    'Submission': {
        'required': True,
        'type': 'dict',
        'schema': {
            'NCBI': {
                'required': True,
                'type': 'dict',
                'schema': {
                    'Username': {
                        'required': True,
                        'type': 'string',
                        'regex': '\s*[\S]+\s*',
                        'coerce': str.strip
                    },
                    'Password': {
                        'required': True,
                        'type': 'binary'
                    },
                    'Spuid_Namespace': {
                        'required': True,
                        'type': 'string',
                        'regex': '\s*[\S]+\s*'
                    },
                    'BioSample_Package': {
                        'required': False,
                        'type': 'string',
                        'nullable': True
                    },
                    'GenBank_Auto_Remove_Failed_Samples': {
                        'required': False,
                        'type': 'boolean',
                        'nullable': True
                    },
                    'Project_Title': {
                        'required': False,
                        'type': 'string',
                        'nullable': True,
                        'coerce': str.strip,
                    },
                    'Publication_Title': {
                        'required': False,
                        'type': 'string',
                        'nullable': True,
                        'coerce': str.strip
                    },
                    'Publication_Status': {
                        'required': False,
                        'type': 'string',
                        'regex': '(?i)(\W|^)(unpublished|in-press|published)(\W|$)',
                        'nullable': True,
                        'coerce': str.strip
                    },
                    'Journal_Title': {
                        'required': False,
                        'type': 'string',
                        'nullable': True,
                        'coerce': str.strip
                    },
                    'Publication_Year': {
                        'required': False,
                        'type': 'string',
                        'nullable': True,
                        'coerce': str.strip,
                        "regex": r"^\d{4}$"
                    },
                    'Publication_Volume': {
                        'required': False,
                        'type': 'string',
                        'nullable': True,
                        'coerce': str.strip
                    },
                    'Publication_Issue': {
                        'required': False,
                        'type': 'string',
                        'nullable': True,
                        'coerce': str.strip
                    },
                    'Publication_Pages': {
                        'required': False,
                        'type': 'string',
                        'nullable': True,
                        'coerce': str.strip
                    },
                    'Publication_PubMed_ID': {
                        'required': False,
                        'type': 'string',
                        'nullable': True,
                        'coerce': str.strip,
                        'regex': r"^[0-9]+$"
                    },
                    'Specified_Release_Date': {
                        'required': True,
                        'type': 'string',
                        'regex': '((?i)(\W|^)(\d+\s*(days|weeks|months)|\d{4}-\d{2}-\d{2})(\W|$))|(^\s*$)',
                        'nullable': True
                    },
                    'Link_Sample_Between_NCBI_Databases': {
                        'required': True,
                        'type': 'boolean',
                        'nullable': True
                    },
                    'Add_Definition_Line_Accessions': {
                        'required': False,
                        'type': 'boolean',
                        'nullable': True
                    },
                    'Description': {
                        'required': True,
                        'type': 'dict',
                        'schema': {
                            'Organization': {
                                'required': True,
                                'type': 'dict',
                                'schema': {
                                    'Role': {
                                        'required': True,
                                        'type': 'string'
                                    },
                                    'Type': {
                                        'required': True,
                                        'type': 'string'
                                    },
                                    'Name': {
                                        'required': True,
                                        'type': 'string'
                                    },
                                    'Address': {
                                        'required': True,
                                        'type': 'dict',
                                        'schema':{
                                            'Affil': {
                                                'required': True,
                                                'type': 'string'
                                            },
                                            'Div': {
                                                'required': True,
                                                'type': 'string'
                                            },
                                            'Street': {
                                                'required': True,
                                                'type': 'string'
                                            },
                                            'City': {
                                                'required': True,
                                                'type': 'string'
                                            },
                                            'Sub': {
                                                'required': True,
                                                'type': 'string'
                                            },
                                            'Postal_Code': {
                                                'required': True,
                                                'type': 'string'
                                            },
                                            'Country': {
                                                'required': True,
                                                'type': 'string'
                                            },
                                            'Email': {
                                                'required': True,
                                                'type': 'string',
                                                'regex': '^[a-zA-Z0-9_.+-]+@[a-zA-Z0-9-]+\.[a-zA-Z0-9-.]+$'
                                            },
                                            'Phone': {
                                                'required': False,
                                                'type': 'string',
                                                'nullable': True
                                            }
                                        }
                                    },
                                    'Submitter': {
                                        'required': True,
                                        'type': 'dict',
                                        'schema': {
                                            'Email': {
                                                'required': True,
                                                'type': 'string',
                                                'regex': '^[a-zA-Z0-9_.+-]+@[a-zA-Z0-9-]+\.[a-zA-Z0-9-.]+$'
                                            },
                                            'Alt_Email': {
                                                'required': False,
                                                'type': 'string',
                                                'dependencies': ['Email'],
                                                'regex': '(^\s*$)|(^[a-zA-Z0-9_.+-]+@[a-zA-Z0-9-]+\.[a-zA-Z0-9-.]+$)',
                                                'nullable': True
                                            },
                                            'Name': {
                                                'required': True,
                                                'type': 'dict',
                                                'schema': {
                                                    'First': {
                                                        'required': True,
                                                        'type': 'string'
                                                    },
                                                    'Last': {
                                                        'required': True,
                                                        'type': 'string'
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}
